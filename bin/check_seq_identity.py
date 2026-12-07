from Bio import SeqIO
from collections import Counter

def compare_fasta_files(file1, file2):
    seqs1 = list(SeqIO.parse(file1, "fasta"))
    seqs2 = list(SeqIO.parse(file2, "fasta"))

    if len(seqs1) != len(seqs2):
        return False

    counter1 = Counter(str(record.seq) for record in seqs1)
    counter2 = Counter(str(record.seq) for record in seqs2)

    return counter1 == counter2

import sys
file1 = sys.argv[1]
file2 = sys.argv[2]

if compare_fasta_files(file1, file2):
    print("The two FASTA files contain the same sequences, regardless of order")
else:
    print("The two FASTA files are not identical.")
