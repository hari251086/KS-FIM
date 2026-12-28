"""Cell helpers shared by the notebook generators gen_nb4.py and gen_nb5.py.

Code cells hold one Wolfram Language expression each, stored as
Cell[BoxData["..."], "Input"] (the format notebook 2 uses). EE in a code cell
stands for \\[CapitalEpsilon]. Text uses \\[Name] escapes so the file stays
ASCII."""

cells = []


def title(t): cells.append(("Title", t))
def section(t): cells.append(("Section", t))
def text(t): cells.append(("Text", t))
def code(t): cells.append(("Input", t.replace("EE", r"\[CapitalEpsilon]")))


def write(path):
    def esc(s):
        return s.replace('"', '\\"').replace("\n", "\\n")

    body = [f'Cell[BoxData["{esc(t)}"], "Input"]' if kind == "Input" else f'Cell["{esc(t)}", "{kind}"]'
            for kind, t in cells]
    out = ["(* Content-type: application/vnd.wolfram.mathematica *)", "", "(*** Wolfram Notebook File ***)",
           "(* http://www.wolfram.com/nb *)", "", "Notebook[{", ",\n".join(body), "}]"]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"{len(cells)} cells, {sum(1 for k, _ in cells if k == 'Input')} input")
