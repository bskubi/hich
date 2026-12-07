"""Built-in hook `file`: one cell per input file, named after the file.

For protocols that write each cell to its own FASTQ (for example plate-based snm3C-seq),
the barcode is `<library>:<file name without extension>`. Use a sample-sheet column
instead (ctx.row["cell"]) if the file name is not the cell name.
"""

from hich.hook import templates


def edit(records, ctx):
    cell = ctx.filename.split(".")[0]
    barcode = f"{ctx.row['library']}:{cell}"
    for template in templates(records):
        for record in template:
            record.set_tag("CB", barcode, value_type="Z")
        yield from template
