import pandas as pd
import numpy as np
import sys

def aggregate_genes(df):
    # Aggregate the dataframe on the gene column
    agg_df = df.groupby('gene').agg({
        'lof.oe': lambda x: list(x),
        'lof.pLI': lambda x: list(x),
        'lof.z_score': lambda x: list(x)
    }).reset_index()
    return agg_df

def main(genes_extended_path, gnomad_plof_path, output_path):
    # Read the input files into dataframes
    df_genes_extended = pd.read_csv(genes_extended_path, sep='\t', header=None, names=['chr','start','end','gene'])
    df_gnomad_plof = pd.read_csv(gnomad_plof_path, sep='\t')

    # Drop all columns from the second dataframe except the specified ones
    df_gnomad_plof = df_gnomad_plof[['gene', 'lof.oe', 'lof.pLI', 'lof.z_score']]
    df_gnomad_plof = df_gnomad_plof.astype({'lof.oe': float, 'lof.pLI': float, 'lof.z_score': float})

    # Aggregate the second dataframe on the gene column
    df_gnomad_plof_agg = aggregate_genes(df_gnomad_plof)

    # Merge the two dataframes on the "gene" column
    merged_df = pd.merge(df_genes_extended, df_gnomad_plof_agg, on='gene', how='left')

    # Columns to check for empty values
    columns_to_check = ['lof.oe', 'lof.pLI', 'lof.z_score']
    # Replace empty values with '.'
    # Consider both NaN and empty strings as empty values
    merged_df[columns_to_check] = merged_df[columns_to_check].replace({np.nan: '.', '': '.'})

    # Write the merged dataframe to the output file
    merged_df.to_csv(output_path, sep='\t', index=False, header=False)

if __name__ == '__main__':
    if len(sys.argv) != 4:
        print("Usage: python add_plof.py <genes_extended> <gnomad_plof> <genes_extended_wPLOF>")
        sys.exit(1)

    genes_extended_path = sys.argv[1]
    gnomad_plof_path = sys.argv[2]
    output_path = sys.argv[3]

    main(genes_extended_path, gnomad_plof_path, output_path)