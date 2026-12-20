"""
Express the mutations in an ancestral node-data JSON relative to the reference
sequence of a Nextclade dataset instead of the inferred root.

TreeTime reports the inferred root sequence as the `reference` and therefore no
mutations on the root branch. This replaces the `reference` nucleotide and
amino acid sequences with the dataset reference and its translations, and adds
the differences between the dataset reference and the inferred root to the
root branch, as `augur ancestral --root-sequence` does.
"""
import argparse
import json

from Bio import Phylo
from Bio.Seq import Seq

from nextclade_dataset import read_reference

NUC_AMBIGUOUS = set("NRYSWKMBDHV")
AA_AMBIGUOUS = set("XBZJ")


def root_mutations(reference, root, ambiguous):
    if len(reference) != len(root):
        raise ValueError(f"Reference length {len(reference)} differs from inferred root length {len(root)}")
    return [f"{r}{pos}{a}" for pos, (r, a) in enumerate(zip(reference, root), start=1)
            if r != a and a not in ambiguous]


def translate_cds(reference, annotation):
    cds = Seq(reference[annotation["start"] - 1:annotation["end"]])
    if annotation["strand"] == "-":
        cds = cds.reverse_complement()
    return str(cds.translate())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--node-data", required=True, help="ancestral node-data JSON with the inferred root as reference")
    parser.add_argument("--tree", required=True, help="Newick tree the node data belongs to")
    parser.add_argument("--nextclade-dataset", required=True, help="Nextclade dataset directory whose reference the alignment is relative to")
    parser.add_argument("--output", required=True, help="node-data JSON with mutations relative to the dataset reference")
    args = parser.parse_args()

    with open(args.node_data) as fh:
        node_data = json.load(fh)
    root = node_data["nodes"].setdefault(Phylo.read(args.tree, "newick").root.name, {})

    reference = str(read_reference(args.nextclade_dataset).seq).upper()
    root["muts"] = root_mutations(reference, node_data["reference"]["nuc"], NUC_AMBIGUOUS) + root.get("muts", [])
    node_data["reference"]["nuc"] = reference

    for cds, annotation in node_data["annotations"].items():
        if cds == "nuc" or cds not in node_data["reference"]:
            continue
        reference_aa = translate_cds(reference, annotation)
        aa_muts = root.setdefault("aa_muts", {})
        aa_muts[cds] = root_mutations(reference_aa, node_data["reference"][cds], AA_AMBIGUOUS) + aa_muts.get(cds, [])
        node_data["reference"][cds] = reference_aa

    with open(args.output, "w") as fh:
        json.dump(node_data, fh, indent=1)
