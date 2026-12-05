
"""
Loop over snakemake files and add only the second line 
"""
with open(output, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["inseq", "outseq", "Nin", "Nout", "Sin", "Sout", "N", "S", "Dn", "Ds", "pN", "pS", "dN", "dS", "dN/dS"])
    for result in snakemake.input:
        with open(result, "r") as file:
            next(file)  # Skip first line
            second_line = next(file).strip().split(",")
            writer.writerow(second_line)
