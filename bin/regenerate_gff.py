import sys
import os
import re
from collections import defaultdict
from copy import deepcopy as dp

# ---------------------------------------------------
__author__ = "zhoubiaofeng<zhoubiaofeng@scbg.ac.cn>"
__update__ = "2025-11-19"
# -------------------------------------------------

class regenerateGFF:
    def __init__(self, chrpre='', out="OUT", keepUTR=False, gdic={}, gpdict={}, chrids=[], 
                       gene_info_dict:dict={},  mrna_info_dict:dict={}, pep_info_dict:dict={},
                       exon_info_dict:dict={},  utr_info_dict:dict={}):
        self.chrpre= chrpre 
        self.out = out 
        self.keepUTR = keepUTR
        self.gdic = gdic 
        self.gpdict = gpdict
        self.chrids = chrids
        self.gene_info_dict = gene_info_dict
        self.mrna_info_dict = mrna_info_dict
        self.pep_info_dict = pep_info_dict
        self.exon_info_dict = exon_info_dict
        self.utr_info_dict = utr_info_dict
     
    def regenerateGFF(self):
        gcoordfile = open(self.out+".gene.coords",'w')
        mcoordfile = open(self.out+".mrna.coords",'w')
        regff = open(self.out + ".gff3",'w')
        relongestgff = open(self.out + ".longest.gff3",'w')
        reinfo = open(self.out + ".info",'w')
        relongestid = open(self.out + ".longest.id",'w')
        ID = 100
        sca_dict = defaultdict()
        mrna_coord = defaultdict()
        sca_list = []
        g_id = []
        gene_summary_dic = defaultdict(list)
        
        for c in self.chrids:
            ginc = dp(self.gpdict[c])
            ginc.sort(key=lambda x: int(x[1]))
            
            for eg in ginc:
                geneid, gchrn, gstart, gend = eg[0], c, eg[1], eg[2]
                e = self.gene_info_dict[geneid]
                des = e[8:]

                if e[0] not in sca_list:
                    sca_list.append(e[0])
                    ID = 100
                    ### so the chromosome name in GFF must be start with Chr, and contig name in GFFmust be start with Contig
                    if e[0].startswith('Chr'):
                        pre = self.chrpre
                        sca_dict[gchrn] = re.sub(r'Chr', '', e[0])
                        #sca_dict[e[0]] = re.sub(r'[^0-9]', '', e[0]) # only retain digit, for chromosome name like Chr10a.
                    else:
                        sca_dict[gchrn] = re.sub(r'Contig', '', e[0])
                        pre = self.chrpre+"UN"
                
                current_g = des[0].split("=")[1]
                new_g = pre + sca_dict[gchrn] + 'G' + '{:06d}'.format(ID)
                gcoordfile.write(f'{current_g}\t{new_g}\n')
                g_id.append(new_g)
                ID += 100
                regff.write("%s\tID=%s;\n"%("\t".join(e[:8]), new_g))
                relongestgff.write("%s\tID=%s;\n"%("\t".join(e[:8]), new_g))
                
                transcriptid = 1
                longest_transcript_string = []
                longest_for_now = 0 
                for mrna_id in self.gdic[current_g]:
                    e = self.mrna_info_dict[mrna_id]
                    oriental = e[6]
                    current_m = mrna_id
                    new_m = f'{new_g}.{transcriptid}'
                    mcoordfile.write(f'{current_m}\t{new_m}\n')
                    mrna_coord[current_m] = new_m  # mRNA id
                    regff.write("%s\tID=%s;Parent=%s;\n"%("\t".join(e[:8]), new_m, new_g))
                    transcriptid += 1
                    
                    intron_anno, intron_s, intron_c = self.regenerate_intron(current_m, new_m)
                    codon_anno = self.regenerate_codon(current_m, new_m)
                    cds_anno, cds_s, cds_c = self.regenerate_CDS(current_m, new_m)
                    exon_anno, exon_s, exon_c = self.regenerate_exon(current_m, new_m)
                    if longest_for_now < cds_s: 
                        longest_transcript_string = []
                        longest_transcript_string.append("%s\tID=%s;Parent=%s;\n"%("\t".join(e[:8]), new_m, new_g)) # mrna
                    
                    if self.keepUTR:
                        utr_anno = self.regenerate_exon(current_m, new_m)
                        total_anno = intron_anno + codon_anno + cds_anno + exon_anno + utr_anno
                    else: 
                        total_anno = intron_anno + cds_anno + exon_anno
                        for e in sorted(total_anno, key=lambda x: (x[3], x[4])):
                            regff.write("%s\t%s;%s;\n"%("\t".join(e[:8]), e[8], e[9]))
                            if longest_for_now < cds_s:
                                longest_transcript_string.append("%s\t%s;%s;\n"%("\t".join(e[:8]), e[8], e[9])) # each
                    if longest_for_now < cds_s: longest_for_now = cds_s

                    gene_summary_dic[new_g].append([new_m, new_m, new_g, gchrn, gstart, gend, cds_s, cds_c, exon_s, exon_c, intron_s, intron_c])

                for e in longest_transcript_string:
                    relongestgff.write(e)
        gcoordfile.close()
        mcoordfile.close()
        regff.close() 
        relongestgff.close()
        
        for gid in g_id:
            transcript_l = dp(gene_summary_dic[gid])
            transcript_l = sorted(transcript_l, key=lambda x:int(x[6]), reverse = True)
            for n, e_transcript in enumerate(transcript_l):
                if n == 0:
                    relongestid.write(e_transcript[0]+"\n")
                reinfo.write("\t".join([str(x) for x in e_transcript])+'\n')
        reinfo.close()
        relongestid.close()
             
    def regenerate_intron(self, current_m, new_m):
        intron_anno = []
        exon_b = [ [ e[0], e[1], "intron", int(e[3]), int(e[4]), e[5], e[6], e[7]] for e in self.exon_info_dict[current_m] ]
        exon_b = sorted(exon_b, key=lambda x: x[3])
        main_info = self.exon_info_dict[current_m]
        intron_b = []
        prev_end = exon_b[0][4]
        for chrn, source, tp, start, end, score, orient, phase in exon_b[1:]:
            if int(start) - int(prev_end) > 1:               # 有 gap
                intron_b.append([ chrn, source, tp, str(prev_end+1), str(start-1), score, orient, phase])
                prev_end = end
            else: raise ValueError('exon overlapped, %s' %current_m)
        # Chr01   AUGUSTUS        intron  8651    8809    1       -       .       ID=QPON1I01G000100.1.intron3;Parent=QPON1I01G000100.1; 
        oriental = exon_b[0][6]
        intron_size = 0
        if oriental == '+':
            c = 1
            for num, e in enumerate(intron_b):
                intron_anno.append(e + [ f"ID={new_m}.intron{c}", f"Parent={new_m}" ])
                intron_size += int(e[4]) - int(e[3]) + 1
                c+=1
        elif oriental == '-':
            c = len(intron_b)
            for num, e in enumerate(intron_b):
                intron_anno.append(e + [ f"ID={new_m}.intron{c}", f"Parent={new_m}" ])
                intron_size += int(e[4]) - int(e[3]) + 1
                c-=1
        else: raise ValueError("Unknown oriental %s"%current_m)
        return intron_anno, intron_size, len(intron_b)
    
    def regenerate_codon(self, current_m, new_m):
        codon_anno = []
        chrn, source, tp, start, end, score, orient = self.mrna_info_dict[current_m][:7]
        if orient == '+':
            start_codon  = [ chrn, source, 'start_codon', start, str(int(start) + 2), score, orient, '.']
            codon_anno.append(start_codon + [f"ID={new_m}", f"Parent={new_m}"])
            stop_codon  = [ chrn, source, 'start_codon', str(int(end)-2), end, score, orient, '.']
            codon_anno.append(stop_codon + [f"ID={new_m}", f"Parent={new_m}"])
        elif orient == '-':
            start_codon  = [ chrn, source, 'start_codon', str(int(end)-2), end, score, orient, '.']
            codon_anno.append(start_codon + [f"ID={new_m}", f"Parent={new_m}"])
            stop_codon  = [ chrn, source, 'start_codon', start, str(int(start) + 2), score, orient, '.']
            codon_anno.append(stop_codon + [f"ID={new_m}", f"Parent={new_m}"]) 
        else: raise ValueError('Unknown oriental format %s'%new_m)
        return codon_anno
 

    def regenerate_CDS(self, current_m, new_m):
        cds_anno = [] 
        cds_b = [  e[:8] for e in self.pep_info_dict[current_m] ] 
        cds_b = sorted(cds_b, key=lambda x: int(x[3]))
        oriental = cds_b[0][6]
        cds_size = 0
        if oriental == '+':
            c=1 
            for num, e in enumerate(cds_b):
               cds_anno.append(e + [ f"ID={new_m}.CDS{c}", f"Parent={new_m}" ] )
               cds_size += int(e[4]) - int(e[3]) + 1
               c+=1
        elif oriental == '-':
            c=len(cds_b)
            for num, e in enumerate(cds_b):
                cds_anno.append(e + [ f"ID={new_m}.CDS{c}", f"Parent={new_m}" ] )
                cds_size += int(e[4]) - int(e[3]) + 1
                c-=1
        else: raise ValueError('Unknown oriental format %s'%new_m)
        return cds_anno, cds_size, len(cds_b)
    
    def regenerate_exon(self, current_m, new_m):
        exon_anno = []
        exon_b = [ e[:8] for e in self.exon_info_dict[current_m] ]
        exon_b = sorted(exon_b, key=lambda x: int(x[3]))
        oriental = exon_b[0][6]
        exon_size = 0
        if oriental == '+':
            c=1
            for num, e in enumerate(exon_b):
                exon_anno.append(e + [ f"ID={new_m}.exon{c}", f"Parent={new_m}" ] )
                exon_size += int(e[4]) - int(e[3]) + 1
                c+=1
        elif oriental == '-':
            c=len(exon_b)
            for num, e in enumerate(exon_b):
                exon_anno.append(e + [ f"ID={new_m}.exon{c}", f"Parent={new_m}" ] )
                exon_size += int(e[4]) - int(e[3]) + 1
                c-=1
        else: raise ValueError('Unknown oriental format %s'%new_m)
        return exon_anno, exon_size, len(exon_b)
