# Average a sorted, non overlapping bedGraph into fixed width bins.
#
# Takes chrom.sizes first, then the bedGraph. Only the bin being filled and the
# run being extended are held, so memory does not grow with the genome; the
# input has to be position sorted for that to be correct, which it is because
# bedGraphToBigWig needs it anyway.
#
# Adjacent bins with the same value are merged into one row. Without that,
# binning can produce more rows than it removes: a per base bedGraph already
# merges equal runs, averaging 6.7 bases each on these libraries, so a bin
# narrower than that splits runs instead of combining them.
#
# A bin with no coverage is not emitted, which a bigwig reads as zero. The last
# bin of a chromosome is clipped to the chromosome length, since bedGraphToBigWig
# rejects an interval past the end, and its mean is taken over the clipped width.
#
# Usage: awk -v width=10 -f bin_bedgraph.awk chrom.sizes sorted.bg

# Values are compared as text, so two bins that would print identically merge.
function flush_run() {
    if (run_chrom != "") print run_chrom, run_lo, run_hi, run_value
    run_chrom = ""
}

function emit(   lo, hi, value) {
    if (bin < 0) return
    lo = bin * width
    hi = lo + width
    if (hi > size[chrom]) hi = size[chrom]
    if (total > 0 && hi > lo) {
        value = sprintf("%.6g", total / (hi - lo))
        if (run_chrom == chrom && run_hi == lo && run_value == value) {
            run_hi = hi
        } else {
            flush_run()
            run_chrom = chrom
            run_lo = lo
            run_hi = hi
            run_value = value
        }
    }
    total = 0
}

BEGIN { OFS = "\t"; bin = -1; run_chrom = "" }

NR == FNR { size[$1] = $2; next }

{
    if ($1 != chrom) {
        emit()
        flush_run()
        chrom = $1
        bin = -1
    }
    first = int($2 / width)
    last = int(($3 - 1) / width)
    for (b = first; b <= last; b++) {
        lo = b * width
        hi = lo + width
        start = $2 > lo ? $2 : lo
        end = $3 < hi ? $3 : hi
        if (b != bin) {
            emit()
            bin = b
        }
        total += $4 * (end - start)
    }
}

END { emit(); flush_run() }
