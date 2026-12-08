import csv
import pandas as pd

df = pd.read_csv('polyA_filtered.csv')
print(df.columns)
df['occurrences'] = df.groupby('geneID')['geneID'].transform('count')
df['occurrences'] = df.groupby('geneID')['geneID'].transform('count')
df['occurrences'] = df.groupby('geneID')['geneID'].transform('count')

filtered_df = df.loc[df['occurrences'] >= 2 ]
sorted_df = filtered_df.sort_values(by='geneID')
first_df = sorted_df.drop_duplicates(subset='geneID', keep='first')
last_df = sorted_df.drop_duplicates(subset='geneID', keep='last')
combined_df = pd.concat([first_df, last_df], axis=1)
combined_df.to_csv('originalcountsdata1.csv', index=False)





