import sys
import random

# Define file paths
zero_variance_file = sys.argv[1]
input_snplist_file = sys.argv[2]
filtered_snplist_file = sys.argv[3]
output_file = sys.argv[4]

# Read the set of zero variance SNPs to exclude
with open(zero_variance_file, 'r') as zf:
    zero_variance_snps = set(line.strip() for line in zf)

# Filter the input SNP list
filtered_snps = []
with open(input_snplist_file, 'r') as inf:
    for line in inf:
        snp = line.strip()
        if snp not in zero_variance_snps and not snp.startswith('chrY'):
            filtered_snps.append(snp)

# Write the filtered SNP list to a file
with open(filtered_snplist_file, 'w') as outf:
    for snp in filtered_snps:
        outf.write(f"{snp}\n")

# Shuffle and select a random subset of 500,000 SNPs
if len(filtered_snps) > 500000:
    random_subset = random.sample(filtered_snps, 500000)
else:
    random_subset = filtered_snps

# Sort the random subset
random_subset_sorted = sorted(random_subset)

# Write the random sorted subset to the output file
with open(output_file, 'w') as outf:
    for snp in random_subset_sorted:
        outf.write(f"{snp}\n")