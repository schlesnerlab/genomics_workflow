import pandas as pd
import sys

# Define the file paths
file1 = sys.argv[2]
file2 = sys.argv[1]
output_file = sys.argv[3]
adjust_value = int(sys.argv[4])

# Read the first file and store the first 24 values of the first and second columns into a dictionary
dict_values = {}
with open(file1, 'r') as f:
    for i, line in enumerate(f):
        if i >= 24:
            break
        parts = line.strip().split('\t')
        dict_values[parts[0]] = int(parts[1])

# Read the second file into a DataFrame
df = pd.read_csv(file2, sep='\t', header=None, names=['chr', 'start', 'end', 'gene'])

def modify_dataframe(df, value_dict):
    for key, value in value_dict.items():
        mask = df['chr'] == key
        df.loc[mask, 'start'] = df.loc[mask, 'start'].apply(lambda x: x - adjust_value if x - adjust_value > 0 else 0)
        df.loc[mask, 'end'] = df.loc[mask, 'end'].apply(lambda x: x + adjust_value if x + adjust_value <= value else value)
    return df

# Modify the DataFrame
result_df = modify_dataframe(df, dict_values)

# Save the processed DataFrame to a new file
result_df.to_csv(output_file, sep='\t', header=False, index=False)
