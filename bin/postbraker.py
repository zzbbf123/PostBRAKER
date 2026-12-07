import sys
import os
import re
import logging
import argparse
import copy
from collections import defaultdict

__author__ = 'zhoubiaofeng'
__update__ = '20251004,20261206'
__version__ = '0.1.0'


logging.basicConfig(
        format='%(asctime)s <%(filename)s> [%(funcName)s] %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
        )

logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)

Commands_example = f"""\
Commands Example:
   -- function validate --
   PostBraker validate PATH_BRAKER_CDS --workdir WORKDIR

   -- function rebuild -- 
   PostBraker rebuild PATH_BRAKER_PEP PATH_BRAKER_GFF3 -c PATH_BRAKER_CDS -p QDE -o Qdentata --bad-gene bad.geneid --workdir WORKDIR --regenerate --longestid -longestfa

   -- function longest -- 
   PostBraker longest --rawgff3 Qdentata.gff3 --longestid Qdentata.longest.id -o Qdentata --workdir WORKDIR

   -- function summary --
   PostBraker summary --rawgff3 Qdentata.gff3 --longestid Qdentata.longest.id -o Qdentata --workdir WORKDIR
   PostBraker summary --longestgff3 Qdentata.longest.gff3 -o Qdentata --workdir WORKDIR
  
   -- function gffmerge --
   PostBraker gffmerge --prot --rawgff3 --addgff3 --addformat maker -p QDE -o Qdentata --workdir WORKDIR --regenerate
"""


def parse_arguments():
    parser = argparse.ArgumentParser(description="A Pipeline for Processing BRAKER3 Output",
                                     epilog=Commands_example, 
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest="command", help="Subcommands")

    ### subcommand validate
    parser_function1 = subparsers.add_parser("validate", help="validate BRAKER3 gene annotation")
    parser_function1.add_argument("cds", help="Path to BRAKER3 CDS file.")
    parser_function1.add_argument('--workdir', dest='workdir', help='Working directory used for output generation', default=False)
    parser_function1.set_defaults(func=functionmaf1validate)

    ### subcommand regenerate
    parser_function2 = subparsers.add_parser("rebuild", help="Rebuild GFF file and extract the longest CDS and peptide sequences")
    parser_function2.add_argument(
            'prot', help='Path to BRAKER3 PEP file. Required*')
    parser_function2.add_argument(
            'gff', help='Path to BRAKER3 GFF3 file. Required*')
    parser_function2.add_argument("-o", '--out', dest="out", help="Prefix of OUTPUT. default: out", type = str, default='out')
    parser_function2.add_argument("-c", '--cds', dest="cds", help="Path to BRAKER3 CDS file.")
    parser_function2.add_argument('--gff-mode', dest='gffmode', help='GFF format, NCBI or user-defined. default: user-defined', default='user-defined')

    parser_function2.add_argument("-i", '--info', dest="info", help='Use the existed info file (optional).')
    parser_function2.add_argument('--longestid', dest='longest', help="Write out the longest gene ID (info file)", action='store_true')

    parser_function2.add_argument("--regenerate", action='store_true', help="Rebuild the GFF file. default: false")
    parser_function2.add_argument("-p", '--prefix', default='', type=str ,help="The prefix of each geneID (e.g., QDE) in the regenerated GFF3.")
    parser_function2.add_argument("--mode", default="all", help ='Rebuild mode (all or part). all: rebuild the GFF3 file and generate longest CDS/PEP files. part: rebuild the GFF3 file only. default: all')
    parser_function2.add_argument('--longestfa', dest = "longfa", action='store_true', help="Generate the longest FASTA.")
    parser_function2.add_argument('--bad-gene', dest = "badgene", help="Gene IDs of low quality to discard.")

    #parser_function2.add_argument("--summary", dest = "summary", action="store_true", help="Summarize the gene characteristics.", default=False)
    #parser_function2.add_argument("--lonest-id", dest='longestfile', help='if summary, this file must provide')
    parser_function2.add_argument('--workdir', dest='workdir', help='Working directory used for output generation', default=False)
    parser_function2.set_defaults(func=functionmaf2regenerate)
 
    ### subcommand longestgff
    parser_function3 = subparsers.add_parser("longest", help="Generate GFF file with the longest transcript for each gene.")
    parser_function3.add_argument("--rawgff3", dest="rawgff3", help="Path to the regenerated GFF3 file")
    parser_function3.add_argument("--info", dest="infofile", help="Path to the info file")
    parser_function3.add_argument("--longestid", dest="longestid", help="Path to the longest geneid file")
    parser_function3.add_argument("-o", "--outname", dest="outname", help="Prefix of output name")
    parser_function3.add_argument('--workdir', dest='workdir', help='Working directory used for output generation', default=False)
    parser_function3.set_defaults(func=functionmaf3longestgff)
   
    ### subcommand summary
    parser_function4 = subparsers.add_parser("summary", help="Summarize the gene characteristics.")
    parser_function4.add_argument("--rawgff3", dest="rawgff3", help="Path to the regenerated GFF3 file.")
    parser_function4.add_argument("--longestid", dest="longestid", help="Path to the longest geneid file.")
    parser_function4.add_argument("--longestgff3", dest="longestgff3", help="Path to the longest gff3.")
    parser_function4.add_argument("-o", "--outname", dest="prefix", help="Prefix of OUTPUT")
    parser_function4.add_argument("-c", "--chromosome", dest="chromosome", help="Count gene lengths on specific chromosomes. If multiple chromosomes are provided, separate them with commas.")
    parser_function4.add_argument("--chrfile", dest="chrfile", help="File containing chromosomes to retain for counting; one chromosome per line.")
    parser_function4.add_argument("-m", "--mode", dest="mode", help="Raw (R) or Additional (A). Use A if the .genestat.detail file exists. default: Raw.", default = 'Raw')
    parser_function4.add_argument('--workdir', dest='workdir', help='Working directory used for output generation', default=False)
    parser_function4.set_defaults(func=functionmaf4summarygenestat)

    ### subcommand gffmerge 20251119
    parser_function5 = subparsers.add_parser("gffmerge", help="Merge GFF files from different sources. (eg. BRAKRE3 and MAKER2)")
    parser_function5.add_argument('--prot', dest='prot', help='Path to the protein files, split by comma if more than one.')
    parser_function5.add_argument("--rawgff3", dest="rawgff3", help="Regenerated gff3 file (BRAKER3 format). Required*", required = True)
    parser_function5.add_argument("--addgff3", dest="addgff3", help="Addtional gff3 file. Required*", required = True)
    parser_function5.add_argument('--workdir', dest='workdir', help='Working directory used for output generation', default=False)
    parser_function5.add_argument("-o", '--out', dest="out", help="Prefix of OUTPUT, default: out", type = str, default='out')
    parser_function5.add_argument("-p", '--prefix', default='', type=str ,help="The prefix of each geneID (e.g., QDE) in the regenerated GFF3.")
    #parser_function5.add_argument("-s", "--sort", dest="sort", help="Set priority: 01 means the additional GFF3 takes priority over the raw GFF3. default: 10")
    parser_function5.add_argument("--keepUTR", dest="keepUTR", action="store_true", help="Keep UTRs for the additional GFF3.")
    parser_function5.add_argument("--addformat", dest="addformat", help="Additional GFF format (currently: maker only).") 
    parser_function5.add_argument("--regenerate", action='store_true', help="Rebuild the GFF file")
    #parser_function5.add_argument('--buildseq', dest='buildseq', action='store_true', help='Extract longest CDS and peptide sequences')
    parser_function5.set_defaults(func=functionmaf5gffmerge) 

    return parser

cdspattern = r"ID=|.[Cc][Dd][Ss]\d+"

def regenerateGff(f, chrpre, out, pepd, mode, pdic, mdic, gdic, cds_seq_d = False):
    ID = 100
    CHR= 1
    transcriptid = 1
    sca_dict = defaultdict()
    sca_list = []
    sca_coord = defaultdict()
    mrna_coord = defaultdict()
    g_id = []
    m_id = []
    current_g = ''
    new_g = ''

    outfiles = open(out+".gff3", 'w')
    gcoordfile = open(out+".gene.coords",'w')
    mcoordfile = open(out+".mrna.coords",'w')
    for line in open(f, 'r').readlines():
        line = line.strip()
        if line == "" or line.startswith("#"):
            outfiles.write(line+"\n")
            continue
        e = re.split('\t',line)
        des = re.split( '[;]', e[8] )
        
        if e[0] not in sca_list: 
            sca_list.append(e[0])
            ID = 100
            ### so the chromosome name in GFF must be start with Chr, and contig name in GFFmust be start with Contig
            if e[0].startswith('Chr'): 
                pre = chrpre
                sca_dict[e[0]] = re.sub(r'Chr', '', e[0])
                #sca_dict[e[0]] = re.sub(r'[^0-9]', '', e[0]) # only retain digit, for chromosome name like Chr10a.
            else:
                sca_dict[e[0]] = re.sub(r'Contig', '', e[0])
                pre = chrpre+"UN"

        if e[2] == 'gene':
            geneid = des[0].split("=")[1]
            if gdic[geneid]:
                outfiles.write("%s\tID=%s%sG%s;\n"%("\t".join(e[:8]), pre, sca_dict[e[0]], '{:06d}'.format(ID))) # regenerated Gene ID 
                current_g = des[0].split("=")[1]
                new_g = pre + sca_dict[e[0]] + 'G' + '{:06d}'.format(ID)
                gcoordfile.write(f'{current_g}\t{new_g}\n')
                sca_coord[current_g] = new_g
                g_id.append(current_g)
                ID += 100
                transcriptid = 1

        elif e[2] == 'mRNA':
            mrna_id = des[0].split("=")[1]
            if mdic[mrna_id]:
                m_id.append(des[0].split("=")[1]) # good mrna gene id
                current_m = mrna_id
                new_m = f'{new_g}.{transcriptid}'
                mcoordfile.write(f'{current_m}\t{new_m}\n')
                mrna_coord[current_m] = new_m  # mRNA id 
                desinfo = re.sub(f"ID={current_m}", f"ID={new_m}", e[8]) # replace mrna id to new id
                desinfo = re.sub(f"Parent={current_g}", f"Parent={new_g}", desinfo) # replace gene id to new id
                outfiles.write("%s\t%s\n"%("\t".join(e[:8]), desinfo))
                transcriptid += 1

        else:
            for edes in des:
                if edes.startswith('Parent'):
                    parent_mrna = edes.split("=")[1]
                    break 

            if mdic[parent_mrna]:
                desinfo = re.sub(current_m, new_m, e[8])
                outfiles.write("%s\t%s\n"%("\t".join(e[:8]), desinfo))

    outfiles.close()
    gcoordfile.close()
    mcoordfile.close() 

    if pepd:
        with open(out + '.pep.fa', 'w') as f: 
            for item in m_id:
                newtitle = mrna_coord[item] 
                #newtitle = sca_coord[item.split('.')[0]] + '.' + item.split('.')[1]
                f.write(f">{newtitle}\n{pepd[item]}\n")
    if cds_seq_d:
        with open(out + '.cds.fa', 'w') as f:
            for item in m_id:
                newtitle = mrna_coord[item]
                #newtitle = sca_coord[item.split('.')[0]] + '.' + item.split('.')[1]
                f.write(f">{newtitle}\n{cds_seq_d[item]}\n")

    logger.info("Done rebuilding the GFF3 file.")
    if mode == "part": 
        sys.exit()
    elif mode == "all":
        f = open(out+".gff3", 'r').readlines()
        pep_len_c, pep_seq_d, pep_seq_id = getpeplen(parsefasta(out+".pep.fa"))
        if cds_seq_d: 
            cds_len_c, cds_seq_d, cds_seq_id = getpeplen(parsefasta(out+".cds.fa"))
            return f, pep_len_c,cds_len_c,pep_seq_d,cds_seq_d
        else: return f, pep_len_c, {}, pep_seq_d, {}

    else: logger.info('Unknow mode, not all or part.')


def getGoodIDs(info, badids, gids):
    logger.info("Validate gene annotation quality.")
    pdic = defaultdict()  
    mdic = defaultdict()
    gcdict = dict(zip(gids, [ 0 for n in gids ])) # good if count > 0
    gdic = defaultdict() 

    for line in open(info,'r').readlines():
        if line.startswith('#'): continue
        e = re.split('[\t ]', line.strip())
        if e[0] in badids:        
            pdic[e[0]] = 0
            mdic[e[1]] = 0
        else: 
            pdic[e[0]] = 1
            mdic[e[1]] = 1
            gcdict[e[2]] += 1
    for key,value in gcdict.items():
        if value > 0: gdic[key] = 1 
        else: gdic[key] = 0
    return gdic, mdic, pdic

def getGoodIDs_and_sort(info, badids, gids):
    logger.info("Validate gene annotation quality.")
    gdic = defaultdict(list)
    gpdict = defaultdict(list)
    gid = []    

    for line in open(info,'r').readlines():
        if line.startswith('#'): continue
        e = re.split(r'[\t\s]+', line.strip())
        if e[0] in badids: continue
        else:
            gdic[e[2]].append(e[1]) # geneid : [mrnaid]
            if e[2] not in gid: 
                gid.append(e[2])
                gpdict[e[3]].append([e[2], e[4], e[5]]) # geneid : start, end
           
    return gdic, gpdict

def run(gff_file, regenerate=False, chrpre="", out="", prot = False, cds = False, mode="all", badgeneid = [], gffMode='user-defined'):
    chrpre = chrpre.upper()

    logger.info("Start processing")
    pep_len_c, pep_seq_d, pep_seq_id = getpeplen(parsefasta(prot))
    if cds:  cds_len_c, cds_seq_d, cds_seq_id = getpeplen(parsefasta(cds))

    f = open(gff_file, 'r').readlines()
    if gffMode == 'user-defined': pep_d, mrna_d, gene_d, geneids = gff_parser(f, chrpre) # genegrate a raw.info
    elif gffMode == 'ncbi': pep_d, mrna_d, gene_d, geneids = ncbigff_parser(f, chrpre)   # genegrate a raw.info
    else: 
        logger.info("Unknown GFF format. Must be one of: user-defined(BRAKER3 format) or NCBI. Please check.")
        sys.exit(0)
    writeoutstream(pep_d, mrna_d, gene_d, pep_len_c, [], 'raw') # write out into raw.info.
 
    if regenerate:
        gdic, mdic, pdic = getGoodIDs("raw.info", badgeneid, geneids)
        if cds: f, pep_len_c, cds_len_c, pep_seq_d, cds_seq_d = regenerateGff(gff_file, chrpre, out, pep_seq_d, mode, pdic, mdic, gdic, cds_seq_d = cds_seq_d)
        else: f, pep_len_c, cds_len_c, pep_seq_d, cds_seq_d = regenerateGff(gff_file, chrpre, out, pep_seq_d, mode, pdic, mdic, gdic)
        
        if gffMode == 'user-defined': pep_d, mrna_d, gene_d, geneids = gff_parser(f, chrpre) # genegrate a raw.info
        elif gffMode == 'ncbi': pep_d, mrna_d, gene_d, geneids = ncbigff_parser(f, chrpre)   # genegrate a raw.info
        else: pep_d, mrna_d, gene_d, geneids = gff_parser(f, chrpre)                         # genegrate a raw.info

    logger.info("End processing")
    if cds: return pep_d, mrna_d, gene_d, pep_len_c, pep_seq_d, cds_seq_d
    else: return pep_d, mrna_d, gene_d, pep_len_c, pep_seq_d, {}

def gff_parser(f, chrpre):
    ''' Designed to work with GFF files in BRAKER3 format. '''
    pep_d =  defaultdict()
    mrna_d = defaultdict()
    gene_d = defaultdict()
    geneids = []

    for line in f:
        line = line.strip()
        if line.strip() == "":
            continue
        if line.startswith("#"):
            continue
        e = re.split('\t|;',line)
        if e[2] == "CDS":   ## check 
            pepid=""
            transcriptid=""
            for each in e:
                if each.startswith("ID="):        ## check
                    cdspattern = r"ID=|.[Cc][Dd][Ss]\d+"
                    #cdspattern = r"ID=|.CDS\d+"
                    pepid = re.sub(cdspattern,"",each)
                elif each.startswith("Parent="):
                    #transcriptid = each.split("-")[1]
                    transcriptid = each.split("=")[1]
            if pepid not in pep_d.keys():
                pep_d[pepid] = transcriptid
                continue
            else:
                if pep_d[pepid] != transcriptid:
                    logger.info("Error: protein %s has two different parent transcripts."%pepid)
          
        elif e[2] == "mRNA":
            transcriptid = ""
            geneid = ""
            for each in e:
                if each.startswith("ID="):        ## check
                    transcriptid = each.split("=")[1]
                elif each.startswith("Parent="):
                    geneid = each.split("=")[1]
            if transcriptid not in mrna_d.keys():
                mrna_d[transcriptid] = geneid
                continue
            else:
                if mrna_d[transcriptid] != geneid:
                    logger.info("Error: transcript %s has two different parent genes."%transcript)

        elif e[2] == "gene":
            geneid = ""
            for each in e:
                start = e[3]
                end = e[4]
                if each.startswith("ID="):        ## change
                    geneid = each.split("=")[1]
            if geneid not in gene_d.keys():
                gene_d[geneid] = [e[0], start, end]
                geneids.append(geneid)
                continue
            else:
                if gene_d[geneid] != [start,end]:
                    logger.info("Error: Gene %s is located in different genomic regions."%pepid)
        
        else: pass 

    return pep_d, mrna_d, gene_d, geneids

def ncbigff_parser(f, chrpre):
    ''' Designed to work with GFF files in NCBI format. '''
    pep_d =  defaultdict()
    mrna_d = defaultdict()
    gene_d = defaultdict()
    geneids = []
    
    for line in f:
        line = line.strip()
        if line.strip() == "":
            continue
        if line.startswith("#"):
            continue
        e = re.split('\t|;',line)
        if e[2] == "CDS": 
            ''' based on cds get transcript id '''
            pepid=""
            transcriptid=""
            for each in e:
                if each.startswith("ID="):        ## check
                    cdspattern = r"ID=cds-"
                    #cdspattern = r"ID=|.CDS\d+"
                    pepid = re.sub(cdspattern,"",each)
                elif each.startswith("Parent="):
                    #transcriptid = each.split("-")[1]
                    transcriptid = each.split("=")[1]
            if pepid not in pep_d.keys():
                pep_d[pepid] = transcriptid
                continue
            else:
                if pep_d[pepid] != transcriptid:
                    logger.info("Error: protein %s has two different parent transcripts."%pepid)
          
        elif e[2] == "mRNA":
            transcriptid = ""
            geneid = ""
            for each in e:
                if each.startswith("ID="):        ## check
                    transcriptid = each.split("=")[1]
                elif each.startswith("Parent="):
                    geneid = each.split("=")[1]
            if transcriptid not in mrna_d.keys():
                mrna_d[transcriptid] = geneid
                continue
            else:
                if mrna_d[transcriptid] != geneid:
                    logger.info("Error: transcript %s has two different parent genes."%transcript)

        elif e[2] == "gene" or e[2] == 'pseudogene':
            geneid = ""
            for each in e:
                start = e[3]
                end = e[4]
                if each.startswith("ID="):        ## check
                    geneid = each.split("=")[1]
            if geneid not in gene_d.keys():
                gene_d[geneid] = [e[0], start, end]
                geneids.append(geneid)
                continue
            else:
                if gene_d[geneid] != [start,end]:
                    print(geneid,start,end,gene_d[geneid])
                    logger.info("Error: Gene %s is located in different genomic regions."%pepid)
        
        else: pass 

    return pep_d, mrna_d, gene_d, geneids
 
def parsefasta(g):
    # seq dict contains (header , seq length , and seq )
    d = {}
    l = []
    seq=""
    ID=""
    if type(g) == list:
        for e in g:
            for num,value in enumerate(open(g, 'r').readlines()):
                if num == 0:
                    ID = value.strip()[1:]
                    seq=""
                    l.append(ID)
                else:
                    if value[0] == ">": # reset
                        d[ID] = [ID, seq, len(seq)]
                        ID = value.strip()[1:]
                        seq=""
                        l.append(ID)
                    else:
                        seq = seq + value.strip() # generate fasta
    elif type(g) == str: 
        for num,value in enumerate(open(g, 'r').readlines()):
            if num == 0:
                ID = value.strip()[1:]
                seq=""
                l.append(ID)
            else:
                if value[0] == ">": # reset
                    d[ID] = [ID, seq, len(seq)]
                    ID = value.strip()[1:]
                    seq=""
                    l.append(ID)
                else:
                    seq = seq + value.strip() # generate fasta
    else: raise ValueError(f'unknown format of {g}')
    d[ID] = [ID, seq, len(seq)]
    return d, l 

def getpeplen(inpset):
    d=inpset[0]
    l=inpset[1]
    pep_d = defaultdict()
    pep_c = defaultdict() 
    for key,value in d.items():
        name=re.split("[\t ]", key)
        if name[0] not in pep_d.keys():
            pep_d[name[0]] = value[1]
            pep_c[name[0]] = value[2]
        else:
            logger.info("Error: two identical protein IDs found for %s."%(name[0]))
    return pep_c, pep_d,l


#g1.t1 g1.t1     g1      Chr01   1187767 1193120 452
def parse_info(info):
    pd = defaultdict()
    mrd= defaultdict()
    gd = defaultdict()
    for line in open(info,'r').readlines():
        if line.startswith('#'): continue
        element = re.split('[\t ]', line.strip())
        pd[element[0]] = element[1]
        mrd[element[1]]= element[2]
        gd[element[2]] = [element[3], element[4], element[5]]
    return pd,mrd,gd

def writelongest(args, pd, mrd, gd, pep_d, longfa, pep_seq_d, cds_seq_d, out, badgeneid):
    logger.info("Execute the function for selecting the longest transcript.")
    longest = defaultdict(list)
    with open(out + ".info", 'w') as fout:
        fout.write('#Prot_id\tmRNA_id\tGene_id\tChromosome\tStart\tEnd\tProt_Len\n')
        for key,value in pep_d.items(): # pep name : pep len
            if key in badgeneid: continue
            if key not in pd.keys():
               logger.info('%s in protein file, but not in gff file'%(key))
               continue
            if mrd[pd[key]] not in longest.keys(): longest[mrd[pd[key]]] = [ key, value ]
            else:
                if int(value) > int(longest[mrd[pd[key]]][1]): longest[mrd[pd[key]]] = [ key, value ]
            fout.write('%s\t%s\t%s\t%s\t%s\t%s\t%s\n'%(key, pd[key], mrd[pd[key]], gd[mrd[pd[key]]][0], gd[mrd[pd[key]]][1], gd[mrd[pd[key]]][2], pep_d[key]))

    with open(out + ".longest.id", 'w') as f:
        for key,value in longest.items():
            f.write(f'{value[0]}\n')

    if longfa: 
        logger.info("Write out the longest transcript FASTA.")
        with open(out + '.longest.pep.fa', 'w') as f: 
            for key,value in longest.items():
                #f.write(">%s\n%s\n"%(value[0], pep_seq_d[value[0].upper()]))
                f.write(">%s\n%s\n"%(value[0], pep_seq_d[value[0]]))
        if args.cds: 
            with open(out + '.longest.cds.fa', 'w') as f: 
                for key,value in longest.items():
                    #f.write(">%s\n%s\n"%(value[0], cds_seq_d[value[0]].upper()))
                    f.write(">%s\n%s\n"%(value[0], cds_seq_d[value[0]]))

def writeoutstream(pd, mrd, gd, pep_d, badgeneid, out):
    logger.info("Execute the function for selecting the longest transcript.")
    with open(out + ".info", 'w') as fout:
        fout.write('#Prot_id\tmRNA_id\tGene_id\tChromosome\tStart\tEnd\tProt_Len\n')
        for key,value in pep_d.items():
            if key in badgeneid: 
               continue
            if key not in pd.keys():
               logger.info('%s in protein file, but not in gff file'%(key))
               continue
            fout.write('%s\t%s\t%s\t%s\t%s\t%s\t%s\n'%(key, pd[key], mrd[pd[key]], gd[mrd[pd[key]]][0], gd[mrd[pd[key]]][1], gd[mrd[pd[key]]][2], pep_d[key]))

def functionmaf5gffmerge(args, log_file = None):
    rawgff_Path = os.path.abspath(args.rawgff3)
    addgff_Path = os.path.abspath(args.addgff3)
    if args.prot: prot_Paths = [ os.path.abspath(i) for i in re.split(',',args.prot) ]
 
    os.makedirs(args.workdir, exist_ok=True) 
    if args.workdir: os.chdir(args.workdir)
    chrpre = args.prefix.upper()
 
    badgeneid = []

    #prior = [ int(i) for i in args.sort ] 
    #if prior[1] > prior[0]:
    #    f'bedtools subtract -A -a {args.rawgff} -b {args.addgff} |  ' # keep ADD
    #    # bedtools subtract -A -a ${name}/${name}.purged.filter.maker.NLR.rename.onlygood.gff3 -b ${gff} > ${name}/${name}.tmp.gff3 

    from reformat_gff import reformat
    functionparser = reformat(gff3 = rawgff_Path, keeputr = args.keepUTR, GFF_Format=args.addformat, logger=logger, append=False)
    pep_d, pep_len_d, mrna_d, gene_d, geneids, chrids, gene_info_dict, mrna_info_dict, pep_info_dict, exon_info_dict, utr_info_dict = functionparser.reformat_main() 

    if args.addformat == 'maker':
        functionparser = reformat(gff3 = addgff_Path, keeputr = args.keepUTR, GFF_Format=args.addformat, logger= logger, append=True,
                                  pep_d=pep_d, pep_len_d = pep_len_d, mrna_d=mrna_d, gene_d=gene_d, geneids=geneids, chrids=chrids,
                                  gene_info_dict=gene_info_dict, mrna_info_dict=mrna_info_dict, pep_info_dict=pep_info_dict, 
                                  exon_info_dict=exon_info_dict, utr_info_dict=utr_info_dict )
        pep_d, pep_len_d, mrna_d, gene_d, geneids, chrids, gene_info_dict, mrna_info_dict, pep_info_dict, exon_info_dict, utr_info_dict = functionparser.reformat_maker()


    if args.prot: pep_len_c, pep_seq_d, pep_seq_id = getpeplen(parsefasta(prot_Paths))
    else: pep_len_c = dict.fromkeys(pep_d, 0)
    writeoutstream(pep_d, mrna_d, gene_d, pep_len_d, [], 'raw') # write out into raw.info.
     
    if args.regenerate:
        gdic, gpdict = getGoodIDs_and_sort("raw.info", badgeneid, geneids)
        from regenerate_gff import regenerateGFF
        funcRegenerate = regenerateGFF(chrpre=chrpre, out=args.out, keepUTR=args.keepUTR, gdic=gdic, gpdict=gpdict, chrids=chrids,
                                       gene_info_dict=gene_info_dict,  mrna_info_dict=mrna_info_dict, pep_info_dict=pep_info_dict,
                                       exon_info_dict=exon_info_dict,  utr_info_dict=utr_info_dict)
        funcRegenerate.regenerateGFF()

def functionmaf4summarygenestat(args, log_file = None):
    if args.workdir: os.chdir(args.workdir)
    from utils import utils
    chromosomeList = re.split(',', args.chromosome) if args.chromosome else False
    chromosomeList = [ c.strip() for c in open(args.chrfile, 'r').readlines() ] if args.chrfile else False
    functionparser = utils(rawgff3=args.rawgff3, longestid=args.longestid, prefix=args.prefix, logger = logger, longestgff3 = args.longestgff3, chromosomeList = chromosomeList)
    if args.mode == 'Raw' or args.mode == 'R': functionparser.summary_gene_stat()
    elif args.mode == 'Addtional' or args.mode == 'A': functionparser.summary_gene_stat2()
    else: raise ValueError(f'unknow mode {args.mode}, must be one of Raw and Add')

def functionmaf3longestgff(args, log_file=None):
    if args.workdir: os.chdir(args.workdir)
    from utils import utils
    functionparser = utils(rawgff3=args.rawgff3, longestid=args.longestid, prefix=args.outname, logger = logger)
    functionparser.GenerateLongestGff()

def functionmaf2regenerate(args, log_file=None):
    CDS_Path = os.path.abspath(args.cds)
    GFF_Path = os.path.abspath(args.gff)
    PEP_Path = os.path.abspath(args.prot)

    if args.workdir: os.chdir(args.workdir)
    badgeneid = [ i.strip() for i in open(args.badgene, 'r').readlines() ] if args.badgene else []

    if args.info:
        logger.info('Parse INFO - the info file is assigned.')
        pd,mrd,gd = parse_info(args.info)

        pep_len_c, pep_seq_d, pep_seq_id = getpeplen(parsefasta(PEP_Path))
        if args.cds: cds_len_c, cds_seq_d, cds_seq_id = getpeplen(parsefasta(CDS_Path))

        if args.longest:
            longest = defaultdict(list)
            for key,value in pep_len_c.items():
                if mrd[pd[key]] not in longest.keys(): longest[mrd[pd[key]]] = [ key, value ]
                else:
                    if int(value) > int(longest[mrd[pd[key]]][1]): longest[mrd[pd[key]]] = [ key, value ]
            with open(args.out + ".longest.id", 'w') as f:
                for key,value in longest.items(): f.write(f'{value[0]}\n')

            if args.longfa:
                with open(args.out + '.longest.pep.fa', 'w') as f:
                    for key,value in longest.items():
                        f.write(">%s\n%s\n"%(value[0], pep_seq_d[value[0]]))

                if args.cds:
                    with open(args.out + '.longest.cds.fa', 'w') as f:
                        for key,value in longest.items():
                            f.write(">%s\n%s\n"%(value[0], cds_seq_d[value[0]]))
    else:
        if args.regenerate:
            logger.info('Parse INFO - Using regenerate mode. Function: rebuild the GFF3 and generate an INFO file from it.')
            pd, mrd, gd, pep_len_c, pep_seq_d, cds_seq_d = run(GFF_Path, regenerate=True, chrpre=args.prefix, 
                                                               out=args.out, prot = PEP_Path, cds = CDS_Path, mode=args.mode, 
                                                               badgeneid = badgeneid, gffMode=args.gffmode)

        else:
            logger.info('Parse INFO - Use normal mode. Function: retrieve the longest gene ID and generate an INFO file from the raw BRAKER3 GFF3.')
            pd, mrd, gd, pep_len_c, pep_seq_d, cds_seq_d = run(GFF_Path, prot = PEP_Path, cds = CDS_Path, out=args.out, badgeneid = badgeneid, gffMode=args.gffmode)

        if args.longest: writelongest(args, pd, mrd, gd, pep_len_c, args.longfa, pep_seq_d, cds_seq_d, args.out, badgeneid)
        #else: writeoutstream(pd, mrd, gd, pep_len_c, badgeneid, args.out)


def functionmaf1validate(args, log_file=None):
    from validateGene import validate
    CDS_Path = os.path.abspath(args.cds)
    os.makedirs(args.workdir, exist_ok=True)
    if args.workdir: os.chdir(args.workdir)
    functionparser = validate(cds = CDS_Path)
    functionparser.validategene()

def main(log_file):
    parser = parse_arguments()
    args = parser.parse_args()

    if log_file:
        file_handler = logging.FileHandler(log_file, 'w')
        formatter=logging.Formatter(
                fmt='%(asctime)s <%(filename)s> [%(funcName)s] %(message)s',
                datefmt='%Y-%m-%d %H:%M:%S')
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)

    if hasattr(args, "func"):
        args.func(args)
    else:
        parser.print_help()
    
if __name__ == "__main__":
    main(log_file="logs")
