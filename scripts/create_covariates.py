import pandas as pd
import sys

# Check if the file paths are provided
if len(sys.argv) != 4:
    print("Usage: python create_covariates.py <file1_path> <file2_path> <output_path>")
    sys.exit(1)

# File paths from the arguments
file1 = sys.argv[1]
file2 = sys.argv[2]
file3 = sys.argv[3]

with open(file3, 'r') as f:
    column_names = f.readline().strip().split()
    column_names[0] = column_names[0].lstrip('#')

# Read the files into pandas DataFrames
df1 = pd.read_csv(file1, delim_whitespace=True)
df2 = pd.read_csv(file2, delim_whitespace=True)#, names=column_names)
df2['FID'] = df2['IID']
df2.drop('#FID', axis=1, inplace=True)

# Merge the DataFrames based on the 'ID' column
merged_df = pd.merge(df1[['FID', 'genetic_sex']], df2, on='FID')
merged_df = merged_df[['FID', 'IID','PC1', 'PC2' ,'PC3', 'PC4', 'PC5', 'PC6', 'PC7', 'PC8', 'PC9', 'PC10','genetic_sex']]

# Save the result to a new file
merged_df.to_csv(file3, sep=' ', index=False)
