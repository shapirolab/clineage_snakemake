import pysam
import re
import itertools


def split_ms_genotypes_name(ms_genotypes_name):
    genotypes_plus = ms_genotypes_name.split(":")
    prefix = genotypes_plus[0]  # amplicon
    return prefix, tuple(genotypes_plus[1:])


def get_ms_genotypes_from_strings_tuple(genotype_strings_tuple):
    ms_genotypes = tuple(
        [
            get_for_string(s) \
            for s in genotype_strings_tuple
            ]
    )
    return ms_genotypes


def get_for_string(s):
    # py3: m = re.fullmatch("([1-9][0-9]*)=([1-9][0-9]*)", s)
    m = re.match("([1-9][0-9]*)=([1-9][0-9]*)$", s)
    if not m:
        raise ValueError("Bad ms genotype string: {}".format(s))
    msid, rn = m.groups()
    return msid, rn


def read_bam(bam_path):
    with pysam.AlignmentFile(bam_path, "rb") as bamfile:
        for r in bamfile:
            if r.is_unmapped:
                continue
            yield r.query_name, bamfile.getrname(r.reference_id),


def stream_group_alignemnts(bam_path):
    histogram_reads = {}
    cur_amp_id = None
    for read_id, ms_genotypes_name in read_bam(bam_path):
        prefix, ms_genotype_strings = split_ms_genotypes_name(ms_genotypes_name)
        amp_id = int(prefix)
        if amp_id != cur_amp_id:
            if cur_amp_id is not None:
                yield cur_amp_id, histogram_reads
                histogram_reads = {}
            cur_amp_id = amp_id
        histogram_reads.setdefault(ms_genotype_strings, list()).append(read_id)
    else:
        if cur_amp_id is not None:
            yield cur_amp_id, histogram_reads


def genotype_field_names():
    for i in range(1,9):
        yield 'microsatellite_genotype{}'.format(i)


def get_for_msgs(msgs):
    l = list(msgs)
    names = list(genotype_field_names())
    assert len(names) >= len(l)
    none_ms_genotype = None
    ordered_genotypes = dict(itertools.zip_longest(
        names,
        sorted(l),
        fillvalue=none_ms_genotype,
    ))
    return ordered_genotypes


def separate_reads_by_genotypes(bam_path):
    group_alignments_generator = stream_group_alignemnts(bam_path)
    try:
        peek = next(group_alignments_generator)
    except StopIteration:
        raise  # Alignments file contains no valid alignments
    for amp_id, histogram_reads in itertools.chain([peek], group_alignments_generator):
        for msg, read_ids in histogram_reads.items():
            ms_histogram_genotypes = get_for_msgs(
                get_ms_genotypes_from_strings_tuple(msg)
            )
            yield amp_id, ms_histogram_genotypes


def as_rows(ms_genotypes_by_amp):
    for amp_id, ms_histogram_genotypes in ms_genotypes_by_amp:
        for ms, msg in ms_histogram_genotypes.items():
            if msg is None:
                continue
            ms_id, msrn = msg
            yield dict(
                amplicon_id=amp_id,
                microsatelite_id=ms_id,
                repeats_number=msrn,
            )


import pandas as pd

def mapping2histograms(bam_path):
    df_her = pd.DataFrame(as_rows(separate_reads_by_genotypes(bam_path)))

    df = pd.DataFrame(dict(
                    amplicon_id=amp_id,
                    microsatelite_id=ms_id,
                    repeats_number=rn,
                    reads_number=reads_num,
                ) for (amp_id, ms_id, rn), reads_num in df_her.groupby(["amplicon_id", "microsatelite_id", "repeats_number"]).size().items())
    df["sample"] = bam_path
    df_hists = df.pivot_table(index=["sample", "amplicon_id", "microsatelite_id"], columns="repeats_number", values="reads_number").fillna(0)
    return df_hists