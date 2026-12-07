"""Built-in hook `read_name`: the cell barcode is the read name's prefix, before the first ':'.

For read names like `cell0:1`, records get `CB:Z:<library>:cell0`, so plates or
libraries that reuse barcode sequences stay separate. Copy and edit for your own
read-name layout.
"""

from hich.hook import templates


def edit(records, ctx):
    library = ctx.row["library"]
    for template in templates(records):
        cell = template[0].query_name.split(":", 1)[0]
        for record in template:
            record.set_tag("CB", f"{library}:{cell}", value_type="Z")
        yield from template
