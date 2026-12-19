"""Check every reference in a BibTeX file against public metadata.

For entries with a DOI, fetch the record from Crossref (or DataCite for
arXiv/Zenodo DOIs) and compare title, first-author surname and year.
For entries without a DOI, search Crossref by title and report the best hit.

Usage: python scripts/verify_refs.py paper/oup/refs.bib [report.md]
"""
import difflib
import json
import re
import sys
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request

UA = {"User-Agent": "bib-verify/1.0 (reference checker)"}

ACCENTS = {r"\"": "\u0308", r"'": "\u0301", r"`": "\u0300", r"^": "\u0302", r"~": "\u0303",
           r"c": "\u0327", r"v": "\u030c", r"=": "\u0304", r".": "\u0307", r"u": "\u0306"}


def delatex(s):
    s = re.sub(r"\\([\"'`^~=.]|[cvu](?=[\s{]))\s*\{?\\?([A-Za-z])\}?",
               lambda m: m.group(2) + ACCENTS.get(m.group(1), ""), s)
    s = s.replace(r"\o", "o").replace(r"\i", "i").replace(r"\&", "&")
    s = re.sub(r"\\[A-Za-z]+\s*", " ", s)
    return unicodedata.normalize("NFC", s.replace("{", "").replace("}", ""))


def norm(s):
    s = unicodedata.normalize("NFKD", delatex(s))
    s = "".join(c for c in s if not unicodedata.combining(c))
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def parse_bib(text):
    out = []
    for m in re.finditer(r"@(\w+)\{([^,]+),(.*?)\n\}", text, re.S):
        fields = dict((k.lower(), v.strip()) for k, v in
                      re.findall(r"(\w+)\s*=\s*\{((?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*)\}", m.group(3)))
        out.append((m.group(1).lower(), m.group(2).strip(), fields))
    return out


def get_json(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)


def crossref_doi(doi):
    msg = get_json("https://api.crossref.org/works/" + urllib.parse.quote(doi))["message"]
    title = (msg.get("title") or [""])[0]
    fam = ((msg.get("author") or [{}])[0]).get("family", "")
    parts = (msg.get("issued") or {}).get("date-parts") or [[None]]
    return title, fam, parts[0][0], msg.get("container-title", [""])[0] if msg.get("container-title") else ""


def datacite_doi(doi):
    a = get_json("https://api.datacite.org/dois/" + urllib.parse.quote(doi))["data"]["attributes"]
    title = (a.get("titles") or [{}])[0].get("title", "")
    creators = a.get("creators") or [{}]
    fam = creators[0].get("familyName") or creators[0].get("name", "").split(",")[0]
    return title, fam, a.get("publicationYear"), a.get("publisher", "")


def crossref_search(title):
    q = urllib.parse.urlencode({"query.bibliographic": title, "rows": 1})
    items = get_json("https://api.crossref.org/works?" + q)["message"]["items"]
    if not items:
        return None
    it = items[0]
    return ((it.get("title") or [""])[0], ((it.get("author") or [{}])[0]).get("family", ""),
            ((it.get("issued") or {}).get("date-parts") or [[None]])[0][0], it.get("DOI", ""))


def main():
    text = open(sys.argv[1], encoding="utf-8").read()
    report = sys.argv[2] if len(sys.argv) > 2 else None
    rows, problems = [], 0
    for typ, key, f in parse_bib(text):
        title = delatex(f.get("title", ""))
        first = delatex(f.get("author", "").split(" and ")[0].split(",")[0])
        year = f.get("year", "")
        doi = f.get("doi") or f.get("xdoi")
        if not doi:
            m = re.search(r"doi:\s*(10\.\S+?)[,}\s]*$", f.get("howpublished", ""))
            doi = m.group(1) if m else None
        try:
            if doi:
                src = "datacite" if re.match(r"10\.(48550|5281)/", doi) else "crossref"
                try:
                    t, fam, y, venue = (datacite_doi if src == "datacite" else crossref_doi)(doi)
                except urllib.error.HTTPError as e:
                    if e.code == 404 and src == "crossref":
                        src = "datacite"
                        t, fam, y, venue = datacite_doi(doi)
                    else:
                        raise
                ts = difflib.SequenceMatcher(None, norm(title), norm(t)).ratio()
                ok_a = norm(first) in norm(fam) or norm(fam) in norm(first)
                ok_y = str(y) == str(year)
                status = "OK" if ts >= 0.85 and ok_a else "CHECK"
                note = []
                if ts < 0.85:
                    note.append(f"title {ts:.2f}: registry says \"{t}\"")
                if not ok_a:
                    note.append(f"first author registry \"{fam}\" vs bib \"{first}\"")
                if not ok_y:
                    note.append(f"year registry {y} vs bib {year}")
                rows.append((key, status, f"DOI {doi} ({src})", "; ".join(note)))
            elif f.get("eprint") and f.get("archiveprefix", "").lower() == "arxiv":
                xml = urllib.request.urlopen(urllib.request.Request(
                    "https://export.arxiv.org/api/query?id_list=" + f["eprint"], headers=UA), timeout=30).read().decode()
                titles = re.findall(r"<title>([^<]*)</title>", xml)
                t = titles[1] if len(titles) > 1 else ""
                ts = difflib.SequenceMatcher(None, norm(title), norm(t)).ratio()
                status = "OK" if ts >= 0.85 else "CHECK"
                rows.append((key, status, f"arXiv {f['eprint']}", "" if status == "OK" else f"arXiv title \"{t}\""))
            else:
                hit = crossref_search(title + " " + first)
                if hit:
                    t, fam, y, d = hit
                    ts = difflib.SequenceMatcher(None, norm(title), norm(t)).ratio()
                    status = "OK" if ts >= 0.85 else "CHECK"
                    rows.append((key, status, "no DOI; title search",
                                 f"best hit \"{t}\" ({fam}, {y}) doi {d}, title {ts:.2f}"))
                else:
                    rows.append((key, "CHECK", "no DOI; title search", "no hit"))
        except Exception as e:  # network or registry error
            rows.append((key, "ERROR", f"DOI {doi}" if doi else "no DOI", repr(e)[:120]))
        problems += rows[-1][1] != "OK"
        time.sleep(0.2)

    lines = ["| key | status | checked via | notes |", "|---|---|---|---|"]
    lines += [f"| {k} | {s} | {v} | {n} |" for k, s, v, n in rows]
    out = "\n".join(lines) + f"\n\n{len(rows)} entries, {problems} need a look.\n"
    print(out)
    if report:
        open(report, "w", encoding="utf-8").write(out)


if __name__ == "__main__":
    main()
