"""Built-in hook `tag`: the cell barcode is already in a tag on every record.

Copies SOURCE_TAG into CB unchanged. Use it for aligned BAM or CRAM input that already
carries barcodes (for example CB from another pipeline). For another tag (CR before
correction), or to prefix the value with ctx.row["library"] if libraries share barcodes,
copy this file, edit it and give the copy as the hook.
"""

from hich.hook import templates

SOURCE_TAG = "CB"


def edit(records, ctx):
    for template in templates(records):
        barcode = next((r.get_tag(SOURCE_TAG) for r in template if r.has_tag(SOURCE_TAG)), None)
        if barcode is None:
            ctx.count("dropped_no_barcode")
            continue
        for record in template:
            record.set_tag("CB", barcode, value_type="Z")
        yield from template
