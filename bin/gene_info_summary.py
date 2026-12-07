import gffutils
import sys

sp=sys.argv[1]

db = gffutils.create_db(sp+".gff3", dbfn="gff.db", force=True)
transcripts_to_keep = [ x.strip() for x in open(sp+'.longest.id', 'r').readlines() ]

with open(sp+".longest.gff3", "w") as outfile:
    for gene in db.features_of_type("gene"):
        outfile.write(str(gene) + "\n")
        for transcript in db.children(gene, featuretype="mRNA"):
            if transcript.id in transcripts_to_keep:
                outfile.write(str(transcript) + "\n")
                for child in db.children(transcript):
                    outfile.write(str(child) + "\n")

db2 = gffutils.create_db(sp+".longest.gff3", dbfn="gff.db", force=True)
total_gene_length = 0
total_cds_length = 0
total_cds_count = 0
gene_count = 0

for gene in db2.features_of_type("gene"):
    gene_count += 1
    gene_length = gene.end - gene.start + 1
    total_gene_length += gene_length
   
    cds_count = 0
    cds_length = 0
    for cds in db.children(gene, featuretype="CDS"):
        cds_count += 1
        cds_length += cds.end - cds.start + 1
    total_cds_length += cds_length
    total_cds_count += cds_count

average_gene_length = total_gene_length / gene_count
average_cds_length = total_cds_length / total_cds_count
average_cds_per_gene = total_cds_count / gene_count

print(f'{sp} {gene_count} {total_cds_length} {average_gene_length:.2f} {average_cds_length:.2f} {average_cds_per_gene:.2f}')
fout = open(sp+".genestat.sum", 'w')
fout.write(f'{sp} {gene_count} {total_cds_length} {average_gene_length:.2f} {average_cds_length:.2f} {average_cds_per_gene:.2f}\n')
fout.close()
