"""Вёрстка Markdown из notes.py с формулами LaTeX для домашних заданий."""
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from matplotlib import get_data_path


PREAMBLE = r"""
\documentclass[10pt,a4paper]{article}
\usepackage{amsmath,fontspec,graphicx,fancyhdr}
\usepackage[left=17mm,right=17mm,top=21mm,bottom=19mm,headheight=13pt,headsep=11pt]{geometry}
\setmainfont{DejaVuSans.ttf}[Path=./,BoldFont=DejaVuSans-Bold.ttf]
\newfontfamily\heading{DejaVuSerif.ttf}[Path=./]
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\bfseries ЧИСЛЕННАЯ ГАЗОДИНАМИКА\quad / \quad I СЕМЕСТР}
\fancyfoot[L]{\footnotesize Разностные методы\quad • \quad Практикум}
\fancyfoot[R]{\footnotesize\ifnum\value{page}<10 0\fi\thepage}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\setlength{\tabcolsep}{5pt}
\renewcommand{\arraystretch}{1.48}
\raggedright
\raggedbottom
\begin{document}
\fontsize{10}{13.5}\selectfont
"""


def inline(line):
    parts = line.split("$")
    if len(parts) % 2 == 0:
        raise ValueError(f"Незакрытая формула в строке {line}")
    escape = str.maketrans({ch: "\\" + ch for ch in "%&_#{}"})
    return "$".join(s if i % 2 else s.translate(escape) for i, s in enumerate(parts))


def grid(rows):
    header, _, *data = [row.strip("|").split("|") for row in rows]
    columns = "|l|" + "r|" * (len(header) - 1)
    yield rf"{{\centering\begin{{tabular}}{{{columns}}}\hline"
    yield " & ".join(r"\multicolumn{1}{" + ("|" if i == 0 else "") +
                     r"c|}{\bfseries\boldmath " + inline(cell) + "}"
                     for i, cell in enumerate(header)) + r"\\\hline"
    for row in data:
        yield " & ".join(map(inline, row)) + r"\\\hline"
    yield r"\end{tabular}\par}"


def body(path, work):
    yield rf"\fancyhead[R]{{\footnotesize\bfseries {path.stem.upper()}}}"
    rows = []
    for i, line in enumerate(path.read_text().splitlines() + [""]):
        if line.startswith("|"):
            rows.append(line)
            continue
        if rows:
            yield from grid(rows)
            rows.clear()
        if not line:
            continue
        if line == "---":
            yield r"\newpage"
        elif line.startswith("# "):
            yield r"{\heading\LARGE " + inline(line[2:]) + r"\par}"
        elif line.startswith("## "):
            yield r"{\large\bfseries\boldmath " + inline(line[3:]) + r"\par}"
        elif line.startswith("$$") and line.endswith("$$"):
            yield r"{\large\[" + line[2:-2] + r"\]\par}"
        elif line.startswith("!["):
            caption, image = line[2:-1].rsplit("](", 1)
            shutil.copyfile(path.parent / image, work / f"{i}.png")
            height = 335 if image.endswith("viscosity.png") else 465
            yield rf"{{\centering\includegraphics[width=\linewidth,height={height}pt,keepaspectratio]{{{i}.png}}\par}}"
            yield r"{\small " + inline(caption) + r"\par}"
        else:
            yield inline(line) + r"\par"


def render_hw(path):
    local = Path(sys.executable).with_name("tectonic")
    tectonic = shutil.which("tectonic") or shutil.which(str(local))
    if tectonic:
        command = [tectonic, "--untrusted", "report.tex"]
    elif shutil.which("xelatex"):
        command = ["xelatex", "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode", "report.tex"]
    else:
        raise RuntimeError("Для отчётов ДЗ установите Tectonic или XeLaTeX (см. README.md).")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for font in ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSerif.ttf"):
            shutil.copyfile(Path(get_data_path()) / "fonts/ttf" / font, work / font)
        source = "\n".join([PREAMBLE, *body(path, work), r"\end{document}"])
        (work / "report.tex").write_text(source, encoding="utf-8")
        subprocess.run(command, cwd=work, check=True)
        shutil.copyfile(work / "report.pdf", path.with_suffix(".pdf"))
