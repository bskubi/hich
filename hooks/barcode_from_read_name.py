"""Built-in hook `read_name`: the barcode is the read name's start, before the first ':'.

A read named Z0001-ACGTTGCTCC-ATCTGCCA:1 gets the barcode Z0001-ACGTTGCTCC-ATCTGCCA.
To write your own hook, copy this file and change the line after `def barcode(read):`.
"""


def barcode(read):
    return read.name.split(":")[0]
