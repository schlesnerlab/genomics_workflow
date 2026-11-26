import csv
import sys


# This is to create a bed file from a vcf file created by gridss calling SVs

def transform_row(row):
    # Extract the chromosome the variant is called on
    chr_value = str(row[0][3:])
    
    # If there is only a breakpoint called, insert the start site as end site and adapt both values by -/+ 100bp (for security reasons, if breakpoint is not precisly mapped)
    if 'chr' not in row[4] or ':' not in row[4]:
        row[1] = str(max(1,int(row[1]) - 100))
        row.insert(2, str(int(row[1]) + 100))
    # If there is a second coordinate the SV maps to, extract the chromosome it maps to and the corresponding position
    else:
        chr_str = row[4].split(':')[0].split('chr')[1]
        # if the SV is interchromosomal, the second coordinate called is on the other chromosome and useless in a bed file. Therefore again the the start site is introduced as end site and both values adapted by -/+ 100 bp
        if chr_value != chr_str:
            row[1] = str(max(1,int(row[1]) - 100))
            row.insert(2, str(int(row[1]) + 100))
        # if the SV is intrachromosomal, the second coordinate is extracted. Since gridss reports variants in both directions, it has to be checked, which value is larger, so that bed coordinates are from small to large
        else:
            extra_value = row[4].split(':')[1].split('[')[0] if '[' in row[4] else row[4].split(':')[1].split(']')[0]
            if int(extra_value) > int(row[1]):
                row.insert(2, extra_value)
            else:
                row.insert(2, row[1])
                row[1]=extra_value
    return row

# Call main function, opening both files. Process input file line by line
def main(input_file, output_file):
    with open(input_file, 'r', newline='') as infile, open(output_file, 'w', newline='') as outfile:
        reader = csv.reader(infile, delimiter='\t')
        writer = csv.writer(outfile, delimiter='\t')

        for row in reader:
            # Exclude header lines
            if row[0][0] == '#':
                continue
            else:
                transformed_row = transform_row(row)
                writer.writerow(transformed_row)

if __name__ == "__main__":
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    main(input_file, output_file)
