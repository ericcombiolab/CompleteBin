"""Per-bin reassembly (CompleteBin step 4), modelled on MetaWRAP's reassemble_bins.

For every selected bin, the read pairs with a mate on the bin are pulled out of the
BAM files twice (strict and permissive limits on the pair's summed edit distance) and
assembled with SPAdes. Of the original bin and the two reassemblies, the version with the
highest completeness - 5 x contamination is kept, scored with CheckM2 when it is available
and with CompleteBin's own SCG evaluation otherwise; ties go to the larger N50.
"""


def __getattr__(name):
    # Import lazily, so the CLI can use CompleteBin.Reassembly.checkm2 without loading the
    # whole reassembly module and its dependencies.
    if name == "reassemble_bins":
        from CompleteBin.Reassembly.reassemble import reassemble_bins
        return reassemble_bins
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
