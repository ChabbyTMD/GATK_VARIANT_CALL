#!/usr/bin/env python3
"""
Test script to validate chromosome extraction from reference index
"""

import sys
import os

def test_chromosome_extraction(ref_fai_path):
    """Test the chromosome extraction function"""
    chromosomes = []
    try:
        with open(ref_fai_path, 'r') as f:
            for line in f:
                if line.strip():
                    chrom = line.split('\t')[0]
                    chromosomes.append(chrom)
    except FileNotFoundError:
        print(f"ERROR: Reference index file not found: {ref_fai_path}")
        return None
    
    if not chromosomes:
        print(f"ERROR: No chromosomes found in reference index file: {ref_fai_path}")
        return None
    
    print(f"Found {len(chromosomes)} chromosomes/contigs:")
    for i, chrom in enumerate(sorted(chromosomes), 1):
        print(f"  {i:2d}. {chrom}")
    
    return sorted(chromosomes)

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python test_chromosome_extraction.py <path_to_reference.fai>")
        sys.exit(1)
    
    ref_fai = sys.argv[1]
    result = test_chromosome_extraction(ref_fai)
    
    if result:
        print(f"\nChromosome extraction successful! Found {len(result)} intervals.")
    else:
        print("\nChromosome extraction failed!")
        sys.exit(1)