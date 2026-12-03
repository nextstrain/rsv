"""
Helpers to read the reference sequence and CDS coordinates from a Nextclade
dataset directory, and to derive a dataset restricted to a single CDS.
"""
import argparse
import json
import os
from urllib.parse import unquote

from Bio import SeqIO


def read_pathogen_json(dataset):
    with open(os.path.join(dataset, "pathogen.json")) as fh:
        return json.load(fh)


def dataset_file(dataset, key):
    return os.path.join(dataset, read_pathogen_json(dataset)["files"][key])


def read_reference(dataset):
    return SeqIO.read(dataset_file(dataset, "reference"), "fasta")


def _parse_attributes(attributes):
    return {
        key: unquote(value)
        for key, _, value in (field.partition("=") for field in attributes.strip().split(";") if field)
    }


def read_cds_features(dataset):
    """
    Return a dict mapping CDS name to a list of GFF rows (columns split) for
    the dataset's genome annotation. CDS are named following Nextclade's
    attribute priority for the attributes used in the RSV annotations.
    """
    features = {}
    with open(dataset_file(dataset, "genomeAnnotation")) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.rstrip("\n").split("\t")
            if columns[2] != "CDS":
                continue
            attributes = _parse_attributes(columns[8])
            name = next(attributes[key] for key in ("Name", "gene_name", "gene", "locus_tag", "ID") if key in attributes)
            features.setdefault(name, []).append(columns)
    return features


def get_cds_range(dataset, cds):
    """
    Return the 0-based, end-exclusive (start, end) range spanned by *cds* in
    the dataset's reference coordinates.
    """
    features = read_cds_features(dataset)
    if cds not in features:
        raise ValueError(f"CDS {cds!r} not found in genome annotation of {dataset!r}. Available: {', '.join(features)}")
    return (min(int(row[3]) for row in features[cds]) - 1,
            max(int(row[4]) for row in features[cds]))


def subset_dataset(dataset, cds, output_dir):
    """
    Write a minimal Nextclade dataset to *output_dir* whose reference is the
    region spanned by *cds* and whose annotation contains only this CDS.
    """
    start, end = get_cds_range(dataset, cds)
    reference = read_reference(dataset)
    rows = read_cds_features(dataset)[cds]

    os.makedirs(output_dir, exist_ok=True)

    subset_reference = reference[start:end]
    subset_reference.description = ""
    SeqIO.write(subset_reference, os.path.join(output_dir, "reference.fasta"), "fasta")

    with open(os.path.join(output_dir, "genome_annotation.gff3"), "w") as fh:
        fh.write("##gff-version 3\n")
        fh.write(f"##sequence-region {reference.id} 1 {end - start}\n")
        for row in rows:
            shifted = [reference.id, *row[1:3], str(int(row[3]) - start), str(int(row[4]) - start), *row[5:]]
            fh.write("\t".join(shifted) + "\n")

    pathogen = read_pathogen_json(dataset)
    with open(os.path.join(output_dir, "pathogen.json"), "w") as fh:
        json.dump({
            "schemaVersion": pathogen.get("schemaVersion", "3.0.0"),
            "files": {
                "reference": "reference.fasta",
                "genomeAnnotation": "genome_annotation.gff3",
                "pathogenJson": "pathogen.json",
            },
        }, fh, indent=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Derive a Nextclade dataset restricted to the region of a single CDS",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--dataset", required=True, help="Nextclade dataset directory")
    parser.add_argument("--cds", required=True, help="name of the CDS to restrict the dataset to")
    parser.add_argument("--output-dir", required=True, help="directory to write the restricted dataset to")
    args = parser.parse_args()

    subset_dataset(args.dataset, args.cds, args.output_dir)
