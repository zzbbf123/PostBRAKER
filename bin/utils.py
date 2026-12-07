import sys
import os 
import re
from collections import defaultdict 

__author__ = 'zhoubiaofeng'
__update__ = '20250903'

class utils:
    def __init__(self, rawgff3:str="", longestid:str = '', prefix: str = 'out', logger=False, 
                 longestgff3: str='', chromosomeList=False):
        # function regeneratelongestgff
        self.rawgff3 = rawgff3
        self.longestid = longestid
        self.out = prefix
        self.prefix = prefix
        self.logger = logger
        self.longestgff3 = longestgff3
        self.chromosomeList = chromosomeList

    def GenerateLongestGff(self): # discard
        geneid = []
        cdsid = defaultdict()

        for line in open(self.longestid,'r').readlines():
            line = line.strip()
            ele = line.split('.')
            geneid.append(ele[0])
            cdsid[line] = 1
        
        fout = open(self.out + '.longest.gff3', 'w')
        with open(self.rawgff3,'r') as f :
            for line in f:
                ele = re.split(r'[\s\t]+', line.strip())
                if ele[2] == 'gene': fout.write(line)
                else: 
                    if ele[2] == 'mRNA': tid = re.search(r'ID=([^;]+)', ele[8])[1]
                    else: tid = re.search(r'Parent=([^;]+)', ele[8])[1]

                    try:
                        if cdsid[tid] == 1: fout.write(line)
                    except:  continue
        fout.close()

    def summary_gene_stat(self): # Contains functions to rebuild the longest GFF3.
        import gffutils
        
        if self.longestgff3:
            db2 = gffutils.create_db(self.longestgff3, dbfn="longestgff.db", force=True)
        else:
            # 创建 GFF 数据库
            db = gffutils.create_db( self.rawgff3, dbfn="gff.db", force=True)
            if self.logger: self.logger.info("Build Raw GFF3 database Done.")
            transcripts_to_keep = [ x.strip() for x in open(self.longestid, 'r').readlines() ]
        
            with open(self.out + ".longest.gff3", "w") as outfile:
                # 遍历所有基因
                for gene in db.features_of_type("gene"):
                    outfile.write(str(gene) + "\n")
                    # 遍历该基因的所有转录本
                    for transcript in db.children(gene, featuretype="mRNA"):
                        # 如果转录本在保留列表中
                        if transcript.id in transcripts_to_keep:
                            # 写入该转录本及其子特征（如 CDS、exon 等）
                            outfile.write(str(transcript) + "\n")
                            for child in db.children(transcript):
                                outfile.write(str(child) + "\n")
            if self.logger: self.logger.info("Generate Longest Transcript GFF3 File Done")
            db2 = gffutils.create_db(self.out +".longest.gff3", dbfn="longestgff.db", force=True)

        if self.logger:  self.logger.info("Build Longest Transcript GFF3 Database Done.")
        if self.logger:  self.logger.info("Start Counting Gene and CDS Length.")

        total_gene_length = 0
        total_cds_length = 0
        total_cds_count = 0
        gene_count = 0
       
        fe = open(self.out + ".genestat.detail", 'w')
        fe.write('Gene_ID\tGene_Len\tCDS_Num\tCDS_Len\tIntron_Num\tIntron_Len\n')
        for gene in db2.features_of_type("gene"):
            gene_id = gene.attributes["ID"][0]
            gene_count += 1
            gene_length = gene.end - gene.start + 1
            total_gene_length += gene_length
           
            cds_count = 0
            cds_length = 0
            for cds in db2.children(gene, featuretype="CDS"):
                cds_count += 1
                cds_length += cds.end - cds.start + 1
            intron_count = 0
            intron_length = 0
            for intron in db2.children(gene, featuretype="intron"):
                intron_count += 1
                intron_length += intron.end - intron.start + 1
            fe.write(f"{gene_id}\t{gene_length}\t{cds_count}\t{cds_length}\t{intron_count}\t{intron_length}\n")
            total_cds_length += cds_length
            total_cds_count += cds_count
        fe.close()

        average_gene_length = total_gene_length / gene_count
        average_cds_length = total_cds_length / total_cds_count
        average_cds_per_gene = total_cds_count / gene_count
        
        if self.logger: self.logger.info(f'{self.out} {gene_count} {total_cds_length} {average_gene_length:.2f} {average_cds_length:.2f} {average_cds_per_gene:.2f}')
        fout = open(self.out + ".genestat.sum", 'w')
        fout.write(f'SampleName Gene_Num Total_CDS_Len Gene_Len_Average CDS_Len_Average Average_CDS_Per_Gene\n')
        fout.write(f'{self.out} {gene_count} {total_cds_length} {average_gene_length:.2f} {average_cds_length:.2f} {average_cds_per_gene:.2f}\n')
        fout.close()

    def summary_gene_stat2(self): # Only summarize
        chr_gene_dict, gene_chr_dict = self.gffparser2()
        chromosomeList = self.chromosomeList
        print(chromosomeList)
        if chromosomeList:
            if len(chromosomeList) > 1: fout = open(self.prefix + '.selected.genestat.sum', 'w')
            elif len(chromosomeList) == 1: fout = open(self.prefix + f'.{chromosomeList[0]}.genestat.sum', 'w')
            else: raise ValueError('Unknow chromosomeList, please check')
        gene_count, total_gene_length, total_cds_length, total_cds_count, intron_length, intron_count = 0, 0, 0, 0, 0, 0
        with open(self.prefix + ".genestat.detail", 'r') as f:
            for line in f: 
                ele = re.split(r'[\t\s]+', line.strip())
                if ele[0] == "Gene_ID": continue
                # QHYP01G000200   1053    1       1053    0       0
                if chromosomeList: 
                    if gene_chr_dict[ele[0]] in chromosomeList: 
                        gene_count+=1
                        total_gene_length += int(ele[1])
                        total_cds_count += int(ele[2])
                        total_cds_length += int(ele[3])
                        intron_count += int(ele[4])
                        intron_length += int(ele[5])
                else: 
                    gene_count+=1
                    total_gene_length += int(ele[1])
                    total_cds_count += int(ele[2])
                    total_cds_length += int(ele[3])
                    intron_count += int(ele[4])
                    intron_length += int(ele[5])

        average_gene_length = total_gene_length / gene_count
        average_cds_length = total_cds_length / total_cds_count
        average_cds_per_gene = total_cds_count / gene_count

        fout.write(f'SampleName Gene_Num Total_Gene_Len Total_CDS_Len Gene_Len_Average CDS_Len_Average Average_CDS_Per_Gene\n')
        fout.write(f'{self.prefix} {gene_count} {total_gene_length} {total_cds_length} {average_gene_length:.2f} {average_cds_length:.2f} {average_cds_per_gene:.2f}\n')
        fout.close() 

    def gffparser2(self): # for summary_gene_stat2
        chr_gene_dict = defaultdict(list)
        gene_chr_dict = defaultdict()
        with open(self.longestgff3, 'r') as f:
            for line in f:
                if line.startswith("#"): continue
                ele = re.split(r'[\t\s]+', line.strip())
                if ele[2] == 'gene': 
                    # Chr01   AUGUSTUS        gene    23669   24232   .       -       .       ID=QHYP01G000100;
                    geneid = re.search(r'ID=([^;]+)', ele[-1]).group(1)
                    chr_gene_dict[ele[0]].append(geneid)
                    gene_chr_dict[geneid] = ele[0]
        return chr_gene_dict, gene_chr_dict
