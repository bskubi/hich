#!/usr/bin/awk -f
# Base composition of a FASTQ stream, the conversion it shows, and a verdict on the declared one.
#
#   ... | conversion_composition.awk -v input=FILE -v read=R1 -v declared=CT -v chemistry=CtoT
#
# Writes one tab-separated row: input file, read, chemistry, declared conversion (`auto` if
# none was declared), the fractions of C, G, T and A, of the dinucleotides CG, TG and CA,
# the fraction of CpGs the read shows converted (mCtoT only; below), the conversion the read
# shows, and a verdict.
#
# What a read shows (`detected`):
#   CtoT (bisulfite, EM-seq): nearly every unmethylated C is converted, so a CT read is
#        C-depleted relative to G (C < 0.9 G) and a GA read G-depleted relative to C.
#   mCtoT (TAPS): only methylated C, mostly at CpG, is converted, so overall composition
#        barely moves. A converted CpG reads TG in a CT read and CA in a GA read, while an
#        unconverted genome has as many TG as CA (each is the other on the opposite strand).
#        So the TG excess counts converted CpGs and the CG left counts unconverted ones:
#        (TG - CA) / (|TG - CA| + CG) estimates the fraction of CpGs converted, positive in a
#        CT read and negative in a GA read. Mammalian DNA (60-80% of CpGs methylated, about
#        95% of those converted) gives about +-0.7; an unconverted library about +-0.15 at
#        most (a 2% TG/CA bias; 0.25 for the test genome, whose CpGs are not depleted). At
#        least 0.3 is a CT read, at most -0.3 a GA read: set a priori for mammals, to be
#        checked on real TAPS data. A sample with under about a third of its CpGs methylated
#        is `unclear`, and its runs must declare the conversion.
#   Anything closer is `unclear`.
#
# Verdict, for a declared conversion: `pass` if the read shows it, `fail` otherwise; for mCtoT,
# `unclear` (not a failure) when the read shows neither, so a sample with little methylation
# is not stopped. `auto` when nothing was declared.

NR % 4 == 2 {
    n += length($0)
    c += gsub(/C/, "C"); g += gsub(/G/, "G"); t += gsub(/T/, "T"); a += gsub(/A/, "A")
    cg += gsub(/CG/, "CG"); tg += gsub(/TG/, "TG"); ca += gsub(/CA/, "CA")
}

END {
    if (n == 0) { print "conversion_composition.awk: no reads in " input > "/dev/stderr"; exit 1 }
    detected = "unclear"
    converted = ""
    if (chemistry == "CtoT") {
        if (c < 0.9 * g) detected = "CT"
        else if (g < 0.9 * c) detected = "GA"
    } else if (chemistry == "mCtoT") {
        excess = tg - ca
        converted = (excess == 0) ? 0 : excess / ((excess < 0 ? -excess : excess) + cg)
        if (converted >= 0.3) detected = "CT"
        else if (converted <= -0.3) detected = "GA"
        converted = sprintf("%.3f", converted)
    }
    if (declared == "" || declared == "auto") { declared = "auto"; verdict = "auto" }
    else if (detected == declared) verdict = "pass"
    else if (chemistry == "mCtoT" && detected == "unclear") verdict = "unclear"
    else verdict = "fail"
    printf "%s\t%s\t%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.5f\t%.5f\t%.5f\t%s\t%s\t%s\n",
        input, read, chemistry, declared, c/n, g/n, t/n, a/n, cg/n, tg/n, ca/n, converted, detected, verdict
}
