#!/usr/bin/awk -f
# Base composition of a FASTQ stream, the conversion it shows, and a verdict on the declared one.
#
#   ... | conversion_composition.awk -v input=FILE -v read=R1 -v declared=CT -v chemistry=CtoT
#
# Writes one tab-separated row: input file, read, chemistry, declared conversion (`auto` if
# none was declared), the fractions of C, G, T and A, of the dinucleotides CG, TG and CA,
# the conversion the read shows, and a verdict.
#
# What a read shows (`detected`):
#   CtoT (bisulfite, EM-seq): nearly every unmethylated C is converted, so a CT read is
#        C-depleted relative to G (C < 0.9 G) and a GA read G-depleted relative to C.
#   mCtoT (TAPS): only methylated C, mostly at CpG, is converted, so overall composition
#        barely moves. A converted CpG reads TG in a CT read and CA in a GA read, while an
#        unconverted genome has as many TG as CA (each is the other on the opposite strand):
#        TG > 1.1 CA is a CT read, CA > 1.1 TG a GA read. These margins come from simulated
#        data and are to be checked on real TAPS data.
#   Anything closer is `unclear`.
#
# Verdict: `pass` or `fail` for a declared CtoT conversion; `unchecked` for a declared mCtoT
# one, until the TAPS margins are confirmed; `auto` when nothing was declared.

NR % 4 == 2 {
    n += length($0)
    c += gsub(/C/, "C"); g += gsub(/G/, "G"); t += gsub(/T/, "T"); a += gsub(/A/, "A")
    cg += gsub(/CG/, "CG"); tg += gsub(/TG/, "TG"); ca += gsub(/CA/, "CA")
}

END {
    if (n == 0) { print "conversion_composition.awk: no reads in " input > "/dev/stderr"; exit 1 }
    detected = "unclear"
    if (chemistry == "CtoT") {
        if (c < 0.9 * g) detected = "CT"
        else if (g < 0.9 * c) detected = "GA"
    } else if (chemistry == "mCtoT") {
        if (tg > 1.1 * ca) detected = "CT"
        else if (ca > 1.1 * tg) detected = "GA"
    }
    if (declared == "" || declared == "auto") { declared = "auto"; verdict = "auto" }
    else if (chemistry == "CtoT") verdict = (detected == declared) ? "pass" : "fail"
    else verdict = "unchecked"
    printf "%s\t%s\t%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.5f\t%.5f\t%.5f\t%s\t%s\n",
        input, read, chemistry, declared, c/n, g/n, t/n, a/n, cg/n, tg/n, ca/n, detected, verdict
}
