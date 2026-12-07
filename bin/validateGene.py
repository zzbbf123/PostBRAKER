import sys
import os 
from Bio import SeqIO
from Bio.Seq import Seq
from collections import defaultdict

__author__ = 'zhoubiaofeng'
__version__= '0.0.1'
__update__ = '20250708'

'''
Description: This script validates CDS FASTA sequences and reports the following error types: no start codon, no stop codon, length not a multiple of three, or premature stop codon. 
'''

class validate:
    def __init__(self, cds:str=""): 
        self.cds = cds

    def validategene(self):
        q_seq = self.parse_genome(self.cds)
        
        start_codon = ['ATG']
        end_codon = ['TAG', 'TAA', 'TGA']
        nostart = open("nostart", 'w')
        noend = open('noend', 'w')
        not3 = open('notmulti3', 'w')
        noprestop = open('noprestop', 'w')
        tooshort = open("notlonger50", 'w')
        badgeneall = open('bad.geneid', 'w')
        bglist = []

        for gid,seq in q_seq.items():
            isnostart = 0
            isnoend = 0
            isnomulti3 = 0
            isprestop = 0
        
            if seq[:3].upper() not in start_codon:
                nostart.write("%s\n"%gid)
                bglist.append(gid)
                isnostart = 1
            if seq[-3:].upper() not in end_codon:
                noend.write("%s\n"%gid)
                bglist.append(gid)
                isnoend = 1
            if len(seq) % 3 != 0:
                 not3.write("%s\n"%gid)
                 bglist.append(gid)
                 isnomulti3 = 1
            else:
                 ncodon = len(seq)/3
                 codons = [ seq[3*x: 3*(x+1)] for x in range(int(ncodon)) ]
                 stop_codon_c = sum([ codons.count(s) for s in end_codon ])
                 if stop_codon_c > 1:
                     ec_index = []
                     for ec in end_codon:
                         if ec in codons: ec_index.append( codons.index(ec) )
                     if not isnostart and not isnoend:
                         first_time = min(ec_index)
                         noprestop.write("%s\t%d\t%d\n"%(gid, 0, 3 * first_time + 3)) # build bed format file 
                         bglist.append(gid)
            if len(seq) <= 50:
                tooshort.write(f"{gid}\n")
                bglist.append(gid)

        for badg in list(sorted(set(bglist))): badgeneall.write(badg+"\n")

        badgeneall.close() 
        nostart.close()
        noend.close()
        not3.close()
        noprestop.close()
        tooshort.close()

    def parse_genome(self, fasta):
        d={}
        parseRecords=SeqIO.parse(fasta,"fasta")
        for record in parseRecords:
            d[record.id]=record.seq
        return d
