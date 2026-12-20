"""Turn a GEO Series Matrix file into a table with one row per sample and one column per gene."""
from io import StringIO

import pandas as pd


class GeoFormatError(ValueError):
    """Raised when a file is not a usable GEO Series Matrix."""


def parse_series_matrix(text: str) -> pd.DataFrame:
    lines = text.splitlines()

    # The expression table starts at the ID_REF header row. GEO usually quotes it: "ID_REF".
    start = next((i for i, line in enumerate(lines)
                  if line.lstrip('"').startswith("ID_REF")), None)
    if start is None:
        raise GeoFormatError("Not a GEO Series Matrix file: no ID_REF header row found.")

    # Keep the table only. Metadata lines and the end marker start with "!".
    table = [line for line in lines[start:] if line.strip() and not line.startswith("!")]
    data = pd.read_csv(StringIO("\n".join(table)), sep="\t")

    # Use gene symbols when the file is annotated, otherwise the ID_REF values.
    gene_column = "Gene symbol" if "Gene symbol" in data.columns else "ID_REF"
    names = data[gene_column].astype(str).str.strip()
    data = data[data[gene_column].notna() & (names != "")]
    data = data.drop_duplicates(subset=gene_column).set_index(gene_column)
    data = data.drop(columns=["ID_REF"], errors="ignore")

    # Rows become samples, columns become genes.
    samples = data.transpose().apply(pd.to_numeric, errors="coerce")
    samples.index.name = None
    samples.columns = samples.columns.astype(str)

    if samples.empty:
        raise GeoFormatError("The file contains no expression values.")
    return samples
