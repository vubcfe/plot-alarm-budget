"""refs.bib from Crossref/DataCite metadata of the verified DOIs (lit/refs_crossref.json) plus non-DOI sources."""
import json, re
from pathlib import Path
HERE = Path(__file__).resolve().parent
meta = json.load(open(HERE.parent / "lit" / "refs_crossref.json"))
PROTECT = ["Sentinel-2", "Sentinel-1", "Sentinel", "Landsat", "BFAST", "CCDC", "LAI", "SAR", "CNN", "PROBA-V", "Python",
           "Vietnam", "Central Highlands", "Congo", "Nicaragua", "Google Earth Engine", "ESA", "GMES", "ViCoffee-S2",
           "Sen2Cor", "E-detectors", "Benjamini", "Hochberg", "Gaussian", "Belgium", "Linyi", "Andalusia", "Spain", "AAAI"]
TEX = {"&": r"\&", "%": r"\%", "_": r"\_", "#": r"\#"}


def esc(s):
    s = re.sub(r"<[^>]+>", "", str(s)).replace("\n", " ")
    s = re.sub(r"\s+", " ", s).strip()
    for a, b in TEX.items():
        s = s.replace(a, b)
    return s


def title(t):
    t = esc(t)
    if t.isupper():
        t = t.title()
    for w in sorted(PROTECT, key=len, reverse=True):
        t = re.sub(rf"(?<![{{\w]){re.escape(w)}(?![\w}}])", "{" + w + "}", t)
    return t


out = []
for k, m in meta.items():
    au = " and ".join(f"{esc(f)}, {esc(g)}" if g else "{" + esc(f) + "}" for f, g in m["authors"]) or "{Anonymous}"
    typ = m.get("type", "")
    f = {"author": au, "title": title(m["title"]), "year": m["year"], "doi": m["doi"]}
    if typ in ("journal-article",):
        e = "article"; f.update(journal=esc(m["journal"]), volume=m.get("volume", ""), number=m.get("issue", ""),
                                 pages=esc(str(m.get("pages", "")).replace("-", "--")))
    elif typ in ("proceedings-article",):
        e = "inproceedings"; f.update(booktitle=esc(m["journal"]), pages=esc(str(m.get("pages", "")).replace("-", "--")))
    elif typ in ("book", "monograph"):
        e = "book"; f.update(publisher=esc(m.get("publisher", "")))
    else:
        e = "misc"; f.update(howpublished=esc(m.get("journal", "")))
    out.append(f"@{e}{{{k},\n" + ",\n".join(f"  {a}={{{v}}}" for a, v in f.items() if v not in ("", None)) + "\n}")
# fixes for entries whose Crossref metadata lacks fields
fix = {"Vovk2005": dict(author="Vovk, Vladimir and Gammerman, Alex and Shafer, Glenn", publisher="Springer", address="New York")}
for k, d in fix.items():
    for i, s in enumerate(out):
        if s.startswith(("@book{" + k, "@misc{" + k)):
            s = s.replace("{Anonymous}", d["author"])
            if "publisher={}" in s or "publisher=" not in s:
                s = s.replace("\n}", f",\n  publisher={{{d['publisher']}}},\n  address={{{d['address']}}}\n}}")
            out[i] = s
# field corrections checked against the publisher pages (16/12/2026)
import re as _re
def _setf(key, field, val):
    for i, e in enumerate(out):
        if _re.match(r"@\w+\{" + key + ",", e):
            if _re.search(r"\n  " + field + r"=\{", e):
                e = _re.sub(r"(\n  " + field + r"=)\{[^\n]*\}", lambda m: m.group(1) + "{" + val + "}", e)
            else:
                e = e[:-2] + f",\n  {field}={{{val}}}\n}}"
            out[i] = e
_setf("Shin2024", "year", "2024"); _setf("Shin2024", "volume", "2"); _setf("Shin2024", "number", "2")
_setf("Chu1996", "pages", "1045--1065")
_setf("Mao2024", "year", "2024")
_setf("FosterStine2008", "title", "{$\\alpha$}-Investing: a Procedure for Sequential Control of Expected False Discoveries")
_setf("MainKnorn2017", "pages", "1042704"); _setf("MainKnorn2017", "publisher", "SPIE"); _setf("MainKnorn2017", "series", "Proc. SPIE"); _setf("MainKnorn2017", "volume", "10427")
_setf("Page1954", "author", "Page, E. S.")
_setf("Angelopoulos2023", "journal", "Foundations and Trends in Machine Learning")
_setf("Benjamini1995", "journal", "Journal of the Royal Statistical Society: Series B (Methodological)")
out.append("""@misc{EUDR2023,
  author={{European Union}},
  title={Regulation ({EU}) 2023/1115 of the {European} {Parliament} and of the {Council} of 31 {May} 2023 on the making available on the {Union} market and the export from the {Union} of certain commodities and products associated with deforestation and forest degradation},
  howpublished={Official Journal of the European Union, L 150, 206--247},
  year={2023},
  url={http://data.europa.eu/eli/reg/2023/1115/oj}
}""")
out.append("""@misc{fiboaPT,
  author={{IFAP -- Instituto de Financiamento da Agricultura e Pescas}},
  title={Field boundaries for {Portugal} (identifica\\c{c}\\~{a}o de parcelas), 2021--2025, harmonised in the fiboa format},
  howpublished={Source Cooperative},
  year={2025},
  url={https://source.coop/fiboa/pt},
  note={Accessed 2 November 2026}
}""")
(HERE / "refs.bib").write_text("\n\n".join(out) + "\n")
print(len(out), "entries")
