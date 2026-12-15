from Bio import SeqIO, AlignIO
from Bio.SeqRecord import SeqRecord
import argparse

from nextclade_dataset import get_cds_range

def alignfortree(realign, align, dataset, gene, newoutput):
    records = []
    realigned_aln = AlignIO.read(realign, 'fasta')
    insert_length = realigned_aln.get_alignment_length()
    realigned = {s.id:s for s in realigned_aln}
    original = SeqIO.parse(align, "fasta")
    startofgene, endofgene = get_cds_range(dataset, gene)

    for record_original in original:
        sequence_to_insert = realigned.get(record_original.id, None)
        if sequence_to_insert is None:
            sequence_to_insert = '-' * insert_length
        else:
            sequence_to_insert = sequence_to_insert.seq

        newseq = record_original.seq[:startofgene] + sequence_to_insert + record_original.seq[endofgene:]
        newrecord = SeqRecord(newseq, id=record_original.id, description=record_original.description)
        records.append(newrecord)

    SeqIO.write(records, newoutput, "fasta")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="insert the realignment of a CDS into the alignment of the entire genome",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--realign", required=True, help="multiple sequence aligned CDS input FASTA")
    parser.add_argument("--original", required=True, help="entire genome pairwise aligned FASTA")
    parser.add_argument("--nextclade-dataset", required=True, help="Nextclade dataset directory the genome alignment is relative to")
    parser.add_argument("--gene", default="G", help="name of the realigned CDS")
    parser.add_argument("--output", help="output FASTA file")
    args = parser.parse_args()

    alignfortree(args.realign, args.original, args.nextclade_dataset, args.gene, args.output)
