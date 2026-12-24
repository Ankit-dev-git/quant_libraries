import pandas as pd
import numpy as np

source_df = pd.read_csv("data/raw/SPX_options_chain.csv", skiprows=2,
                 usecols=["Expiration Date", "Strike", "Bid", "Ask", "IV", "Bid.1", "Ask.1", "IV.1"])
source_df['T'] = (pd.to_datetime(source_df["Expiration Date"]) - pd.Timestamp('2026-12-24')).dt.days/365
expiry = pd.to_datetime(source_df["Expiration Date"])
source_df['expiry'] = pd.to_datetime(source_df["Expiration Date"])
expiries = pd.to_datetime([
    "2027-02-19", "2027-03-19", "2027-07-16", "2027-09-17",
    "2027-12-17", "2028-06-16", "2028-12-15",
])
source_df = source_df[expiry.isin(expiries)].copy()

# Fit the (C-P) = -D*K + DF, where K is the x-variable. The -slope gives us D for that time T, and c/-slope gives F; We use only the points +-5% from spot
spot = 7378.4399
near_df = source_df.loc[(source_df.Strike < spot*1.05) & (source_df.Strike > spot*0.95) & (source_df.Bid>0) & (source_df["Bid.1"]>0)]

near_df['C_mid'] = (near_df['Bid'] + near_df['Ask'])/2
near_df['P_mid'] = (near_df['Bid.1'] + near_df['Ask.1'])/2

source_df['D'] = np.nan
source_df['F'] = np.nan

for expiration in expiries:
    temp_df = near_df[near_df['expiry'] == expiration]
    slope, intercept = np.polyfit(temp_df['Strike'], temp_df['C_mid'] - temp_df['P_mid'], 1)
    source_df.loc[source_df['expiry'] == expiration, 'D'] = -slope
    source_df.loc[source_df['expiry'] == expiration, 'F'] = -intercept/slope

# Taking bid, ask and vol from the OTM instruments and storing them in bid, ask! For the same K and T, call and put vol match theoritically, but they deviate in reality.
source_df['bid_final'] = np.where(source_df['Strike'] < source_df['F'], source_df['Bid.1'], source_df['Bid'])
source_df['ask_final'] = np.where(source_df['Strike'] < source_df['F'], source_df['Ask.1'], source_df['Ask'])
source_df['iv_final'] = np.where(source_df['Strike'] < source_df['F'], source_df['IV.1'], source_df['IV'])
source_df = source_df.loc[(source_df['bid_final'] > 0) & (source_df['bid_final'] <= source_df['ask_final'])]

source_df['type'] = np.where(source_df['Strike'] < source_df['F'], -1, 1) # -1 if data taken from put OTM, +1 if taken from call OTM
source_df["K_"] =  np.log(source_df['Strike']/source_df['F'])

source_df.drop(["Bid", "Ask", "IV", "Bid.1", "Ask.1", "IV.1", "Expiration Date"], axis = 1, inplace = True)

# Pick 7 strikes per maturity, evenly spaced in log-moneyness K_ = ln(K/F), from -2 to +1.5
selected = []
for expiry_date in expiries:
    temp_df = source_df[source_df['expiry'] == expiry_date]
    atm = temp_df['K_'].abs().idxmin() # this gives the atm as at ATM, ln(K/F) = ln(1) = 0; atm is a row label
    
    # standard deviations (s = ATM vol * sqrt(T)). The range widens with maturity and goes further on the put side, where the skew is. For each target, keep the row whose K_ is closest.
    s = temp_df.loc[atm, 'iv_final']*np.sqrt(temp_df.loc[atm, 'T']) # s = sigma*sqrt(T); 
    
    targets = np.linspace(-2*s, 1.5*s, 7) # creating seven target strikes. As these exact strikes will not be present, we choose the closest one and append their row label to selected
    for target in targets:
        # idxmin returns the row label, which filtering preserves, so it is valid in source_df too .i.e label is preserved from source_df
        selected.append((temp_df['K_'] - target).abs().idxmin())

# set() drops a row picked by two targets; sorted() keeps the original order.
final_df = source_df.loc[sorted(set(selected))].copy()

final_df['K_scaled'] = final_df['Strike']/final_df['F']*100 # K_scaled = 100*K/F
final_df['bid_scaled'] = final_df['bid_final']*100/(final_df['D']*final_df['F']) # price = C * 100/(D*F)
final_df['ask_scaled'] = final_df['ask_final']*100/(final_df['D']*final_df['F']) # price = C * 100/(D*F)

final_df.to_csv('data/processed/SPX_option_chain_processed.csv', index=False, columns = ['T', 'K_scaled', 'bid_scaled', 'ask_scaled', 'type'])
