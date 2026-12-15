from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import argparse

from nextclade_dataset import get_cds_range

def cut(oldalignment, newalignment, dataset, gene, min_length=0):
        records = []
        startofgene, endofgene = get_cds_range(dataset, gene)
        print(gene, startofgene, endofgene, (endofgene-startofgene))

        for entry in SeqIO.parse(oldalignment, 'fasta'):
            newrecord = SeqRecord(entry.seq[startofgene:endofgene], id=entry.id, description=entry.description)
            ungapped_length = len(newrecord.seq.replace('-', ''))
            if ungapped_length > 0 and ungapped_length >= min_length:
                records.append(newrecord)

        SeqIO.write(records, newalignment, "fasta")

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="cut the region of a CDS out of an alignment to the reference of a Nextclade dataset",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--oldalignment", required=True, help="fasta input with alignment of entire genome")
    parser.add_argument("--slicedalignment", required=True, help="fasta output with alignment of relevant part of geome")
    parser.add_argument("--nextclade-dataset", required=True, help="Nextclade dataset directory the alignment is relative to")
    parser.add_argument("--min-length", default=0, type=int, help="minimal length of output sequence")
    parser.add_argument("--gene", required=True, help="name of the CDS to cut out")
    args = parser.parse_args()

    cut(args.oldalignment, args.slicedalignment, args.nextclade_dataset, args.gene, args.min_length)
