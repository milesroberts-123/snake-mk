"""Concatenate the per-orthogroup DnDs tables into one table."""
import csv

header_written = False

with open(snakemake.output[0], "w", newline="") as out:
    writer = csv.writer(out)
    for path in snakemake.input:
        with open(path, newline="") as fh:
            reader = csv.reader(fh)
            header = next(reader, None)
            if header is None:
                continue
            if not header_written:
                writer.writerow(header)
                header_written = True
            writer.writerows(reader)
