"""Typeset MANUSCRIPT.md or SUPPLEMENT.md cleanly with the Bioinformatics OUP class."""
from pathlib import Path
import json, re, shutil, sys

P = Path(__file__).resolve().parent
META_PATH = P / "author_meta.json"
DEFAULT_META = {
    "author": "Pratul Gupta",
    "short_author": "P. Gupta",
    "affiliation": "Independent Undergraduate Researcher",
    "email": "pratulgupta2007@gmail.com",
}
META = json.loads(META_PATH.read_text(encoding="utf8")) if META_PATH.exists() else DEFAULT_META


def split_blocks(text: str):
    """Split markdown into logical blocks while keeping fenced ```...``` blocks intact."""
    blocks = []
    cur = []
    in_fence = False
    for line in text.splitlines():
        if line.strip().startswith("```"):
            cur.append(line)
            in_fence = not in_fence
            if not in_fence:
                blocks.append("\n".join(cur).strip())
                cur = []
            continue
        if in_fence:
            cur.append(line)
        elif line.strip() == "":
            if cur:
                blocks.append("\n".join(cur).strip())
                cur = []
        else:
            cur.append(line)
    if cur:
        blocks.append("\n".join(cur).strip())
    return [b for b in blocks if b]


def strip_audit_links(s: str) -> str:
    """Remove workspace relative receipt links anywhere in prose while keeping external URLs."""
    # Remove trailing clusters of links separated by ·
    rel_link = r"\[[^\]]+\]\((?!https?://)[^)]+\)"
    s = re.sub(r"(?:\s*·\s*)?" + rel_link + r"(?:\s*·\s*" + rel_link + r")*", "", s)
    # Convert external markdown links [label](https://...) -> label (\url{https://...}) or \url if label==url
    def ext_repl(m):
        label, url = m.group(1), m.group(2)
        esc_url = url.replace("%", r"\%").replace("#", r"\#")
        if label.strip() == url.strip() or label.lower() in ("article", "conference paper", "repository", "source"):
            return r"\url{" + esc_url + "}"
        return f"{label} (" + r"\url{" + esc_url + "})"
    s = re.sub(r"\[([^\]]+)\]\((https?://[^)]+)\)", ext_repl, s)
    return re.sub(r"[ \t]{2,}", " ", s).strip()


def escape_prose(seg: str) -> str:
    """Escape LaTeX specials and apply bold/italic/code/citations on non-math prose."""
    # Protect \url{...} tokens first
    urls = []
    def save_url(m):
        urls.append(m.group(0))
        return f"@@URL{len(urls)-1}@@"
    seg = re.sub(r"\\url\{[^}]+\}", save_url, seg)

    # Protect inline code `...` (with \allowbreak after _ and - to prevent right-margin clipping)
    codes = []
    def save_code(m):
        c = m.group(1)
        for ch, rep in [("\\", r"\textbackslash{}"), ("%", r"\%"), ("&", r"\&"), ("#", r"\#"), ("{", r"\{"), ("}", r"\}"), ("^", r"\textasciicircum{}"), ("~", r"\textasciitilde{}"), ("×", r"\(\times\)"), ("–", "--"), ("—", "---"), ("’", "'")]:
            c = c.replace(ch, rep)
        c = c.replace("_", r"\_\allowbreak{}")
        c = c.replace("-", r"-\allowbreak{}")
        codes.append(r"\texttt{" + c + "}")
        return f"@@CODE{len(codes)-1}@@"
    seg = re.sub(r"`([^`]+)`", save_code, seg)

    for c, tex in [
        ("%", r"\%"),
        ("&", r"\&"),
        ("_", r"\_"),
        ("#", r"\#"),
        ("’", "'"),
        ("‘", "`"),
        ("“", "``"),
        ("”", "''"),
        ("−", "-"),
        ("–", "--"),
        ("—", "---"),
        ("×", r"\(\times\)"),
        ("≤", r"\(\leq\)"),
        ("≥", r"\(\geq\)"),
        ("≈", r"\(\approx\)"),
        ("→", r"\(\to\)"),
        ("<", r"\(<\)"),
        (">", r"\(>\)"),
        ("†", r"\(\dagger\)"),
        ("‡", r"\(\ddagger\)"),
    ]:
        seg = seg.replace(c, tex)

    seg = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", seg)
    seg = re.sub(r"\*(.+?)\*", r"\\emph{\1}", seg)
    seg = re.sub(
        r"\[(\d+(?:\s*,\s*\d+)*)\]",
        lambda m: r"\citep{" + ",".join("ref" + i.strip() for i in m.group(1).split(",")) + "}",
        seg,
    )
    # Prevent double parentheses ((Author, Year)) when \citep{...} occurs inside parenthetical prose
    def fix_paren_cites(s: str) -> str:
        out, depth, i, n = [], 0, 0, len(s)
        while i < n:
            if s[i] == "(":
                depth += 1; out.append("("); i += 1
            elif s[i] == ")":
                depth = max(0, depth - 1); out.append(")"); i += 1
            elif depth > 0 and s.startswith(r"\citep{", i):
                out.append(r"\citealt{"); i += len(r"\citep{")
            else:
                out.append(s[i]); i += 1
        return "".join(out)
    seg = fix_paren_cites(seg)

    for idx, val in enumerate(codes):
        seg = seg.replace(f"@@CODE{idx}@@", val)
    for idx, val in enumerate(urls):
        seg = seg.replace(f"@@URL{idx}@@", val)
    return seg


def fmt(s: str) -> str:
    """Format prose while preserving $$...$$ and $...$ LaTeX math spans verbatim."""
    s = strip_audit_links(s)
    math_spans = []
    def save_math(m):
        math_spans.append(m.group(0))
        return f"@@MATH{len(math_spans)-1}@@"
    s = re.sub(r"\$\$[\s\S]+?\$\$|\$(?!\s)([^$\n]+?)(?<!\s)\$|\$[^$\s]\$", save_math, s)
    s = escape_prose(s)
    for idx, mspan in enumerate(math_spans):
        if mspan.startswith("$$") and mspan.endswith("$$"):
            inner = mspan[2:-2].strip()
            s = s.replace(f"@@MATH{idx}@@", r"\[" + inner + r"\]")
        else:
            s = s.replace(f"@@MATH{idx}@@", mspan)
    return s


def parse_align_spec(sep_line: str, ncols: int) -> str:
    raw = [c.strip() for c in sep_line.strip().strip("|").split("|")]
    spec = []
    for c in raw[:ncols]:
        if c.startswith(":") and c.endswith(":"):
            spec.append("c")
        elif c.endswith(":"):
            spec.append("r")
        else:
            spec.append("l")
    while len(spec) < ncols:
        spec.append("l")
    return "".join(spec)


def render_one(is_supp: bool):
    raw_text = (P.parent / ("SUPPLEMENT.md" if is_supp else "MANUSCRIPT.md")).read_text(encoding="utf8").strip()
    blocks = split_blocks(raw_text)
    first = 1 if is_supp else next(i for i, b in enumerate(blocks) if b.startswith("## 1."))
    abstract = (
        "Supplementary methods, implementation details, extended comparator tables, and per-locus measurements."
        if is_supp
        else r"\\ ".join(fmt(s) for s in blocks[2:first])
    )

    email_tex = META.get("email", "")
    corresp_tex = (r"\corresp{$^\ast$To whom correspondence should be addressed. E-mail: \texttt{" + email_tex.replace("_", r"\_") + r"}}") if email_tex else ""

    tex = [
        r"\documentclass[numsec,namedate,webpdf,modern,large]{oup-authoring-template}",
        r"\newcommand{\societylogo}{}",
        r"\graphicspath{{../figures/}}",
        r"\begin{document}\journaltitle{Bioinformatics}\copyrightyear{2027}\pubyear{2027}\appnotes{ISMB/ECCB Proceedings Submission}\firstpage{1}",
        r"\title[CompacTile]{" + fmt(blocks[0][2:].strip()) + "}",
        r"\author[1,$\ast$]{" + escape_prose(META["author"]) + "}",
        r"\address[1]{\orgname{" + escape_prose(META["affiliation"]) + "}}",
        corresp_tex,
        r"\abstract{" + abstract + "}",
        r"\keywords{positional k-mer indexing, content-defined chunking, pangenome indexing, de Bruijn unitigs, HLA genotyping}\maketitle",
    ]
    if is_supp:
        tex.append(r"\renewcommand{\thesection}{S\arabic{section}}\renewcommand{\thetable}{S\arabic{table}}\renewcommand{\thefigure}{S\arabic{figure}}")

    caption = None
    table_custom_num = None
    for block in blocks[first:]:
        block = block.strip()
        if block.startswith("## References"):
            break
        if block.startswith("```"):
            lines_f = block.splitlines()
            header = re.sub(r"^algorithm\s+", "", lines_f[0][3:].strip())
            body = "\n".join(lines_f[1:-1])
            formatted_lines = []
            for ln in body.splitlines():
                if not ln.strip():
                    formatted_lines.append(r"\smallskip")
                    continue
                indent = len(ln) - len(ln.lstrip(" "))
                pad = (r"\hspace*{" + f"{0.9 * (indent // 2):.1f}em" + "}") if indent >= 2 else ""
                formatted_lines.append(pad + fmt(ln.strip()))
            title_line = (r"\noindent\textbf{" + fmt(header) + r"}\par\smallskip" + "\n") if header and header != "text" else ""
            alg_body = []
            for idx_l, fl in enumerate(formatted_lines):
                if fl == r"\smallskip":
                    alg_body.append(r"\par\smallskip\noindent ")
                else:
                    if idx_l > 0 and formatted_lines[idx_l - 1] != r"\smallskip":
                        alg_body.append(r"\\ " + "\n")
                    alg_body.append(fl)
            box = (
                r"\begin{figure}[t]\footnotesize\raggedright\hrule\smallskip" + "\n"
                + title_line
                + r"\noindent " + "".join(alg_body)
                + r"\par\smallskip\hrule\end{figure}"
            )
            tex.append(box)
        elif block.startswith("## "):
            tex.append(r"\section{" + fmt(re.sub(r"^## (?:S?\d+\.?\s*)?", "", block)) + "}")
        elif block.startswith("### "):
            tex.append(r"\subsection{" + fmt(re.sub(r"^### (?:\d+\.\d+\.?\s*|S\d+(?:\.\d+)?\.?\s*)?", "", block)) + "}")
        elif block.startswith("!["):
            m = re.fullmatch(r"!\[([\s\S]*?)\]\(([^)]+)\)", block)
            assert m, f"Bad image block: {block}"
            alt, path = m.groups()
            fname = Path(path).name
            fig_w = ".92\\textwidth" if is_supp else ".76\\textwidth"
            tex.append(
                r"\begin{figure*}[t]\centering\includegraphics[width=" + fig_w + "]{"
                + fname
                + r"}\figalttext{"
                + fmt(alt.replace("\n", " "))
                + "}"
            )
        elif re.match(r"^\*\*Figure S?\d+\.\*\*", block):
            tex.append(r"\caption{" + fmt(re.sub(r"^\*\*Figure S?\d+\.\*\*\s*", "", block)) + "}" + r"\end{figure*}")
        elif re.match(r"^\*\*Table S?\d+[A-Z]?\.", block):
            m_tag = re.match(r"^\*\*Table (S?\d+[A-Z]?)\.", block)
            table_custom_num = m_tag.group(1) if (m_tag and m_tag.group(1)[-1].isalpha()) else None
            m_cap = re.match(r"^\*\*Table S?\d+[A-Z]?\.\s*(.*?)\*\*\s*(.*)$", block, flags=re.S)
            if m_cap:
                head_t, rest_t = m_cap.groups()
                full_cap = (head_t.strip() + (" " + rest_t.strip() if rest_t.strip() else "")).strip()
                caption = fmt(full_cap)
            else:
                caption = fmt(re.sub(r"^\*\*Table S?\d+[A-Z]?\.?\s*", "", block))
        elif block.startswith("|"):
            raw_lines = [ln for ln in block.splitlines() if ln.strip()]
            sep_lines = [ln for ln in raw_lines if re.match(r"^\|[\s:\-|]+\|$", ln.strip())]
            data_lines = [ln for ln in raw_lines if not re.match(r"^\|[\s:\-|]+\|$", ln.strip())]
            cells = [[fmt(x.strip()) for x in ln.strip().strip("|").split("|")] for ln in data_lines]
            assert caption and cells, f"Missing caption or cells for table: {block[:120]}"
            ncols = len(cells[0])
            col_spec = parse_align_spec(sep_lines[0], ncols) if sep_lines else ("l" * ncols)
            max_cell_len = max(len(c) for row in cells for c in row)
            prose_table = ncols <= 5 and max_cell_len > 60
            wide = ncols >= 6 or prose_table
            env = "table*" if (ncols >= 5 or prose_table) else "table"
            if table_custom_num:
                tex.append(r"\addtocounter{table}{-1}\renewcommand{\thetable}{" + table_custom_num + "}")
            if prose_table and ncols == 4:
                col_spec = r"p{0.20\textwidth}p{0.17\textwidth}p{0.13\textwidth}p{0.40\textwidth}"
                sizing = r"\footnotesize\setlength{\tabcolsep}{3.2pt}"
            elif not is_supp and ncols >= 8:
                sizing = r"\footnotesize\setlength{\tabcolsep}{1.4pt}"
            elif ncols >= 10:
                sizing = r"\scriptsize\setlength{\tabcolsep}{1.8pt}"
            elif ncols >= 8:
                sizing = r"\scriptsize\setlength{\tabcolsep}{2.2pt}"
            elif ncols >= 7:
                sizing = r"\footnotesize\setlength{\tabcolsep}{2.4pt}"
            elif wide:
                sizing = r"\footnotesize\setlength{\tabcolsep}{3.2pt}"
            else:
                sizing = r"\footnotesize\setlength{\tabcolsep}{2.6pt}"
            t_out = [
                rf"\begin{{{env}}}[t]\centering{sizing}\caption{{{caption}}}",
            ]
            if is_supp and ncols >= 6:
                t_out.append(r"\resizebox{\ifdim\width>\textwidth\textwidth\else\width\fi}{!}{%")
            t_out.append(rf"\begin{{tabular}}{{{col_spec}}}\hline")
            t_out.append(" & ".join(cells[0]) + r"\\\hline")
            for row in cells[1:]:
                t_out.append(" & ".join(row) + r"\\")
            t_out.append(r"\hline\end{tabular}" + ("}" if (is_supp and ncols >= 6) else ""))
            t_out.append(rf"\end{{{env}}}")
            tex.append("\n".join(t_out))
            if table_custom_num:
                tex.append(r"\renewcommand{\thetable}{S\arabic{table}}" if is_supp else r"\renewcommand{\thetable}{\arabic{table}}")
                table_custom_num = None
            caption = None
        elif block.startswith("- "):
            items = [fmt(re.sub(r"^-\s+", "", ln.strip())) for ln in block.splitlines() if ln.strip().startswith("- ")]
            tex.append(r"\begin{itemize}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}\setlength{\parsep}{0pt}" + "".join(r"\item " + it for it in items) + r"\end{itemize}")
        elif re.match(r"^\d+\.\s+", block):
            items = []
            cur_item = []
            for ln in block.splitlines():
                if re.match(r"^\d+\.\s+", ln.strip()):
                    if cur_item:
                        items.append(" ".join(cur_item))
                    cur_item = [re.sub(r"^\d+\.\s+", "", ln.strip())]
                else:
                    cur_item.append(ln.strip())
            if cur_item:
                items.append(" ".join(cur_item))
            tex.append(r"\begin{enumerate}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}\setlength{\parsep}{0pt}" + "".join(r"\item " + fmt(it) for it in items) + r"\end{enumerate}")
        else:
            tex.append(fmt(block))

    if is_supp:
        tex.append(r"\clearpage\bibliographystyle{oup-abbrvnat}\bibliography{refs}\end{document}")
    else:
        tex.append(r"\bibliographystyle{oup-abbrvnat}\bibliography{refs}\end{document}")
    out_tex = P / ("Supplement.tex" if is_supp else "CompacTile.tex")
    out_tex.write_text("\n\n".join(t for t in tex if t), encoding="utf8")
    print("Rendered", out_tex)


if "--all" in sys.argv:
    render_one(False)
    render_one(True)
else:
    render_one("--supplement" in sys.argv)
