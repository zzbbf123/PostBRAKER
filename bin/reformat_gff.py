import sys
import os
import re
from collections import defaultdict

# ---------------------------------------------------
__author__ = "zhoubiaofeng<zhoubiaofeng@scbg.ac.cn>"
__update__ = "2025-11-19"
# -------------------------------------------------

class reformat:
    def __init__(self, gff3:str="", keeputr:bool = False, GFF_Format:str='maker', logger=False, append:bool=False,
                       pep_d:dict={}, mrna_d:dict={}, gene_d:dict={}, pep_len_d:dict={}, 
                       geneids:list=[], chrids:list=[],
                       gene_info_dict:dict={},  mrna_info_dict:dict={}, pep_info_dict:dict={}, 
                       exon_info_dict:dict={},  utr_info_dict:dict={}):

        # function regeneratelongestgff
        self.gff3 = gff3
        self.keeputr = keeputr
        self.GFF_Format = GFF_Format
        self.logger = logger
        self.append = append
        self.pep_d = pep_d
        self.pep_len_d = pep_len_d
        self.mrna_d = mrna_d
        self.gene_d = gene_d
        self.geneids = geneids
        self.chrids = chrids
        self.gene_info_dict = gene_info_dict
        self.mrna_info_dict = mrna_info_dict
        self.pep_info_dict = pep_info_dict
        self.exon_info_dict = exon_info_dict
        self.utr_info_dict = utr_info_dict

    def reformat_maker(self):
        if self.append:
            pep_d = self.pep_d
            pep_len_d = self.pep_len_d
            mrna_d = self.mrna_d
            gene_d = self.gene_d
            geneids = self.geneids
            chrids = self.chrids
            gene_info_dict = self.gene_info_dict
            mrna_info_dict = self.mrna_info_dict
            pep_info_dict = self.pep_info_dict
            exon_info_dict = self.exon_info_dict
            utr_info_dict = self.utr_info_dict     # mrna:e
        else:
            pep_d =  defaultdict()
            pep_len_d = defaultdict()
            mrna_d = defaultdict()
            gene_d = defaultdict()
            geneids = []
            chrids = []
            gene_info_dict = defaultdict()
            mrna_info_dict = defaultdict()
            pep_info_dict = defaultdict(list) 
            exon_info_dict = defaultdict(list)
            utr_info_dict = defaultdict(list)

        f = open(self.gff3, 'r').readlines()
        for line in f: 
            if line.startswith('#'): continue
            if line.strip() == "": continue

            e = re.split('[\t|;]', line.strip())
            if e[0] not in chrids: chrids.append(e[0])
            if e[2] == "CDS":   ## change
                pepid=""
                transcriptid=""
                for each in e:
                    if each.startswith("Parent="): pepid = transcriptid = re.split('=', each)[1]
                if pepid not in pep_d.keys():
                    pep_d[pepid] = transcriptid
                    pep_info_dict[transcriptid].append(e)
                    pep_len_d[pepid] = int(e[4]) - int(e[3]) + 1
                    continue
                else:
                    if pep_d[pepid] != transcriptid: self.logger.info("error: protein %s has two different parent transcription."%pepid)
                    else: 
                        pep_info_dict[transcriptid].append(e) 
                        pep_len_d[pepid]+=(int(e[4]) - int(e[3]) + 1)

            elif e[2] == 'exon':
                transcriptid=""
                for each in e:
                    if each.startswith("Parent="): transcriptid = re.split('=', each)[1]
                exon_info_dict[transcriptid].append(e)
            
            elif e[2] == 'five_prime_UTR' or e[2] == 'three_prime_UTR':
                transcriptid=""
                for each in e:
                    if each.startswith("Parent="): transcriptid = re.split('=', each)[1]
                utr_info_dict[transcriptid].append(e)

            elif e[2] == "mRNA":
                transcriptid = ""
                geneid = ""
                for each in e:
                    if each.startswith("ID="):  transcriptid = each.split("=")[1]
                    elif each.startswith("Parent="):  geneid = each.split("=")[1]
                if transcriptid not in mrna_d.keys():
                    mrna_d[transcriptid] = geneid
                    mrna_info_dict[transcriptid] = e
                    continue
                else:
                    if mrna_d[transcriptid] != geneid: self.logger.info("error: transcript %s has two different parent gene."%transcript)
                    
            elif e[2] == "gene":
                geneid = ""
                for each in e:
                    chrn, start,end = e[0], e[3], e[4]
                    if each.startswith("ID="):  geneid = each.split("=")[1]
                if geneid not in gene_d.keys():
                    gene_d[geneid] = [chrn, start, end]
                    geneids.append(geneid)
                    gene_info_dict[geneid] = e
                    continue
                else:
                    if gene_d[geneid] != [chrn, start,end]:
                        self.logger.info("error: gene %s has two different region."%geneid)
                        self.logger.info("g1:%s-%s and g2:%s-%s"%( gene_d[geneid][0],gene_d[geneid][1],start,end ))
            else: pass
        return pep_d, pep_len_d, mrna_d, gene_d, geneids, chrids, gene_info_dict, mrna_info_dict, pep_info_dict, exon_info_dict, utr_info_dict

    def reformat_main(self): # 'user-defined' this is a main format
        if self.append:
            pep_d = self.pep_d
            pep_len_d = self.pep_len_d
            mrna_d = self.mrna_d
            gene_d = self.gene_d
            geneids = self.geneids
            chrids = self.chrids
            gene_info_dict = self.gene_info_dict
            mrna_info_dict = self.mrna_info_dict
            pep_info_dict = self.pep_info_dict
            exon_info_dict = self.exon_info_dict
            utr_info_dict = self.utr_info_dict     # mrna:e
        else:
            pep_d =  defaultdict()
            pep_len_d = defaultdict()
            mrna_d = defaultdict()
            gene_d = defaultdict()
            geneids = []
            chrids = []
            gene_info_dict = defaultdict()
            mrna_info_dict = defaultdict()
            pep_info_dict = defaultdict(list)
            exon_info_dict = defaultdict(list)
            utr_info_dict = defaultdict(list)

        f = open(self.gff3, 'r').readlines()
        for line in f:
            line = line.strip()
            if line.strip() == "":
                continue
            if line.startswith("#"):
                continue
            e = re.split('\t|;',line)
            if e[0] not in chrids: chrids.append(e[0])
            if e[2] == "CDS":   ## change
                pepid=""
                transcriptid=""
                for each in e:
                    if each.startswith("ID="):        ## change
                        cdspattern = r"ID=|.[Cc][Dd][Ss]\d+"
                        #cdspattern = r"ID=|.CDS\d+"
                        pepid = re.sub(cdspattern,"",each)
                    elif each.startswith("Parent="):
                        #transcriptid = each.split("-")[1]
                        transcriptid = each.split("=")[1]
                if pepid not in pep_d.keys():
                    pep_d[pepid] = transcriptid
                    pep_info_dict[transcriptid].append(e)
                    pep_len_d[pepid] = int(e[4]) - int(e[3]) + 1
                    continue
                else:
                    if pep_d[pepid] != transcriptid:
                        self.logger.info("error: protein %s has two different parent transcription."%pepid)
                    else:
                        pep_info_dict[transcriptid].append(e)
                        pep_len_d[pepid] += int(e[4]) - int(e[3]) + 1

            elif e[2] == 'exon':
                transcriptid=""
                for each in e:
                    if each.startswith("Parent="): transcriptid = re.split('=', each)[1]
                exon_info_dict[transcriptid].append(e)

            elif e[2] == 'five_prime_UTR' or e[2] == 'three_prime_UTR':
                transcriptid=""
                for each in e:
                    if each.startswith("Parent="): transcriptid = re.split('=', each)[1]
                utr_info_dict[transcriptid].append(e)

            elif e[2] == "mRNA":
                transcriptid = ""
                geneid = ""
                for each in e:
                    if each.startswith("ID="):        ## change
                        transcriptid = each.split("=")[1]
                    elif each.startswith("Parent="):
                        geneid = each.split("=")[1]
                if transcriptid not in mrna_d.keys():
                    mrna_d[transcriptid] = geneid
                    mrna_info_dict[transcriptid] = e
                    continue
                else:
                    if mrna_d[transcriptid] != geneid:
                        self.logger.info("error: transcript %s has two different parent gene."%transcript)
    
            elif e[2] == "gene":
                geneid = ""
                for each in e:
                    chrn, start, end = e[0], e[3], e[4]
                    if each.startswith("ID="):        ## change
                        geneid = each.split("=")[1]
                if geneid not in gene_d.keys():
                    gene_d[geneid] = [chrn, start, end]
                    geneids.append(geneid)
                    gene_info_dict[geneid] = e
                    continue
                else:
                    if gene_d[geneid] != [chrn, start,end]:
                        self.logger.info("error: gene %s has two different region."%geneid)
            
            else: pass 
    
        return pep_d, pep_len_d, mrna_d, gene_d, geneids, chrids, gene_info_dict, mrna_info_dict, pep_info_dict, exon_info_dict, utr_info_dict
