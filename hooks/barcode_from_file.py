"""Built-in hook `file`: one cell per input file, named after the file.

A file named MS8A_MP.Z0001.fastq.gz gives every read in it the barcode MS8A_MP, the name
up to its first '.'. For protocols that write each cell to its own FASTQ, such as
plate-based snm3C-seq. If the file name is not the cell's name, use a sample-sheet column:
return read.row["cell"].
"""


def barcode(read):
    return read.file.split(".")[0]
