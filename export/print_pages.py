"""The printed pages of a notebook: its text, its figures and the code extracts of its text, without the code cells.

Used by export.sh. The notebook itself is not changed. For the print
  - the set-up cell and the cells that display the source of module functions are left out (tags "setup", "source-display"),
  - the code of every other cell is hidden by the exporter,
  - the printed output of a cell (text and tables) is left out, because the text types every result it uses, and its
    figures stay. Cells tagged "correction" keep their whole output, which shows the code before and after a
    correction and the result tables that moved,
  - a cell tagged "log" loses its figures as well (cells whose output the text does not describe),
  - a cell tagged "hand" (a page written by hand, which the build of the full book puts in) is left out unless
    PrintPages.keep_hand is set,
  - a blank that is still to be filled in (a run of \\_) prints as nothing, with no line and no box.
The code extracts that the text prints are part of the text cells, so they stay.
"""
import re

from nbconvert.preprocessors import Preprocessor
from traitlets import Bool

REMOVE_CELL_TAGS = {"setup", "source-display"}
BLANK = re.compile(r"(?:\\_){4,}")
KEEP_OUTPUT_TAG = "correction"
LOG_LINE = re.compile(
    r"^\s*(?:wrote \S+\s+\(|saved to \S|written: \[|figures: \[|(?:session\d/)?(?:figures|results|results_as_run|data)/\S+\s+\([\d.]+ kB\)|"
    r"Creating converter from \d|\['[\w.\-]+'(?:, '[\w.\-]+')*\]\s*$|"
    r"response [AB]: \d+ training and \d+ test spectra in \d+ s|model [AB]: \d+ epochs in \d+ s|"
    r"\d+ simulated runs analysed in \d+ s|\d+ live times x \d+ thinned spectra in \d+ s)")


def printed_stream(text):
    """The printed output of a cell without the lines that only report a written file or a running time."""
    kept = [line for line in text.split("\n") if not LOG_LINE.match(line)]
    out = "\n".join(kept)
    out = re.sub(r"\n{3,}", "\n\n", out).lstrip("\n")
    return out if out.strip() else ""


def is_figure_or_code(out):
    """A figure, or a displayed piece of code (the before and after of a correction)."""
    data = out.get("data", {})
    if any(k.startswith("image/") for k in data):
        return True
    return "\\begin{Verbatim}" in "".join(data.get("text/latex", ""))


class PrintPages(Preprocessor):
    keep_hand = Bool(False, help="keep the cells written by hand (the full book)").tag(config=True)

    def preprocess(self, nb, resources):
        cells = []
        for cell in nb.cells:
            tags = set(cell.get("metadata", {}).get("tags", []))
            if tags & REMOVE_CELL_TAGS or ("hand" in tags and not self.keep_hand):
                continue
            if cell.cell_type == "markdown":
                cell["source"] = BLANK.sub("", cell["source"])
            if cell.cell_type == "code":
                outputs = []
                for out in cell.get("outputs", []):
                    if "log" in tags:
                        continue
                    if KEEP_OUTPUT_TAG in tags:
                        if out.get("output_type") == "stream":
                            text = printed_stream(out["text"])
                            if not text:
                                continue
                            out["text"] = text
                        outputs.append(out)
                    elif out.get("output_type") in ("display_data", "execute_result") and is_figure_or_code(out):
                        outputs.append(out)
                cell["outputs"] = outputs
            cells.append(cell)
        nb.cells = cells
        return nb, resources
