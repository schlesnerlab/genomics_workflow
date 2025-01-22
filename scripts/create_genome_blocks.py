import pandas as pd
import numpy as np
import argparse



parser = argparse.ArgumentParser(description='Preprocess CNV file for further analysis')
parser.add_argument('--coverage_file', type=str, help='Folder where the coverage file is located')
parser.add_argument('--outfile', type=str, help='Folder where the output file will be saved')

args = parser.parse_args()

# Step 1: Sort the DataFrame by 'chr' and 'position'
coverage_df = pd.read_csv(args.coverage_file, sep='\t', header=None, names=['chr','pos','mean'], compression='gzip', skiprows=1)

# Function to process each chromosome group
def aggregate_chromosome(group):
    # Calculate the number of blocks
    n_blocks = len(group) // 100
    blocks = [group.iloc[i*100:(i+1)*100] for i in range(n_blocks)]  # Split into blocks of 1000
    
    # Handle the last block if it has fewer than 1000 entries
    if len(group) % 100 != 0:
        blocks.append(group.iloc[n_blocks*100:])
    
    # Aggregate each block
    aggregated = []
    for block in blocks:
        start_pos = block['pos'].iloc[0]
        end_pos = block['pos'].iloc[-1]
        mean_mean = block['mean'].mean()
        aggregated.append([group['chr'].iloc[0], start_pos, end_pos, mean_mean])
    print('1 Iteration done.')
    return pd.DataFrame(aggregated, columns=['chr', 'start', 'end', 'mean'])

# Step 2: Apply the aggregation function to each chromosome group
aggregated_df = pd.concat([aggregate_chromosome(group) for _, group in coverage_df.groupby('chr')])

# Step 3: Write the aggregated DataFrame to a new file
aggregated_df.to_csv(args.outfile, sep='\t', index=False, compression='gzip')

