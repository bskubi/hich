"""Built-in hook `tag`: the barcode is already in the CB tag of aligned BAM or CRAM input.

The tag is written unchanged: one BAM can hold several libraries, so hich does not put the
sample sheet's library in front. For another tag, such as CR (the barcode before
correction), copy this file and change "CB". A read without the tag is dropped, and
counted as reads_dropped.
"""

PREFIX_LIBRARY = False


def barcode(read):
    return read.tag("CB")
