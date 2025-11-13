"""
BEST
(Base Editor Spacer Tool)

author:cbt

usage:python <the path of this file> --gb_file <the path of your gb_file> --gene <GOI> --output <the path of result file>

"""

import re
import pandas as pd
from Bio import SeqIO
import argparse
from Bio import BiopythonParserWarning  
import warnings  
warnings.filterwarnings("ignore", category=BiopythonParserWarning, message="Attempting to parse malformed locus line:.*")


def analyze_sequence(sequence):
    window_size = 23
    results = []
    
    max_pos = len(sequence) - window_size
    if max_pos < 0:
        return results
    
    for window_start in range(max_pos + 1):
        window_end = window_start + window_size
        window = sequence[window_start:window_end]
        
        if window[-2:] != 'gg':
            continue
        
        target_region = window[2:10]
        patterns = re.finditer(r'(caa|cag|cga)', target_region)
        
        for pattern in patterns:
            rel_start = pattern.start() + 2
            abs_start = window_start + rel_start
            
            if abs_start % 3 == 0:
                window_first_20 = window[:20]
                results.append({
                    'spacer_start': window_start,
                    'spacer': window_first_20,
                    'pattern': pattern.group(),
                    'rel_position': rel_start,
                    'abs_position': abs_start
                })
    return results


def analyze_sequence_tgg(sequence):
    window_size = 23
    results = []
    
    max_pos = len(sequence) - window_size
    if max_pos < 0:
        return results
    
    for window_start in range(max_pos + 1):
        window_end = window_start + window_size
        window = sequence[window_start:window_end]
        
        if window[:2] != 'cc':
            continue
        
        target_region = window[12:20]
        patterns = re.finditer(r'tgg', target_region)
        
        for pattern in patterns:
            rel_start = pattern.start() + 9
            abs_start = window_start + rel_start
            
            if abs_start % 3 == 0:
                window_last_20 = window[3:]
                results.append({
                    'spacer_start': window_start + 3,
                    'spacer': window_last_20,
                    'pattern': pattern.group(),
                    'rel_position': rel_start,
                    'abs_position': abs_start + 3
                })
    return results


def find_CDS_spacer(seq):
    seq = str(seq).lower()
    half_seq = seq[:(len(seq) + 1) // 2]
    pos_spacer = analyze_sequence(half_seq)
    nag_spacer = analyze_sequence_tgg(half_seq)
    return pos_spacer + nag_spacer


def find_CDS_spacer_from_gb(gb_file):
    cds_data = []
    for record in SeqIO.parse(gb_file, "genbank"):
        for feature in record.features:
            if feature.type == "CDS":
                try:
                    location = feature.location
                    strand = '+' if location.strand == 1 else '-'
                    qualifiers = feature.qualifiers
                    
                    cds_data.append({
                        'locus_tag': qualifiers.get('locus_tag', ['unknown'])[0],
                        'start': location.start + 1,
                        'end': location.end,
                        'strand': strand,
                        'sequence': str(feature.extract(record.seq)),
                        'length': len(feature.extract(record.seq)),
                        'product': qualifiers.get('product', ['unknown'])[0],
                        'translation': qualifiers.get('translation', ['unknown'])[0]
                    })
                except Exception as e:
                    print(f"error when processing : {str(e)}")
    df = pd.DataFrame(cds_data)
    df['spacer'] = df['sequence'].apply(find_CDS_spacer)
    return df


def main():
    parser = argparse.ArgumentParser(description='fin spacer seq')
    parser.add_argument('--gb_file', required=True, help='path to GenBank ')
    parser.add_argument('--gene', required=True, help='gene name (locus_tag)')
    parser.add_argument('--output', required=True, help='output')
    args = parser.parse_args()
    
    df = find_CDS_spacer_from_gb(args.gb_file)  
    target_spacers = df[df["locus_tag"] == args.gene]["spacer"]  
    
    if not target_spacers.empty:
        spacers = target_spacers.tolist()[0]
        print(f"found {len(spacers)} spacer ")
        for i, spacer in enumerate(spacers, 1):
            print(f"\nspacer {i}：")
            print(f"  spacer: {spacer['spacer']}")
    
    else:
        print(f"no record of {args.gene}")
    
    df.to_csv(args.output)
    print(f"result saved as {args.output}")

if __name__ == '__main__':
    main()