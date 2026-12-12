"""Build manuscript.md (tables, numbered references from references_resolved.json) and manuscript.docx (figures with alt text). System python (python-docx)."""
import re, os, json
from docx import Document
from docx.shared import Pt, Inches
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(HERE, ".."); R = os.path.join(P, "results")
KEYS = ["westreich2010","petersen2012","dahabreh2020","stuart2011","tipton2013","king2006","transp_wo_pos","synth_est","nearviol","overlapw","tnma","thompson2002","berkey1995",
        "edelsbrunner2002","carlsson2009","chazal2021","fasy2014","bauer2021","tralie2018","maria2014","viechtbauer2010","morris2019","colditz1994","bangertdrowns2004","kalaian1996","tannersmith2016"]
refs = json.load(open(os.path.join(R, "references_resolved.json"), encoding="utf8"))
src = open(os.path.join(P, "manuscript_source.md"), encoding="utf8").read()
head, refsec = src.split("## References", 1)
# renumber by first appearance (citations look like [3,4,5] or [12])
order = []
def sub(m):
    nums = [int(x) for x in m.group(1).split(",")]
    out = []
    for n in nums:
        k = KEYS[n - 1]
        if k not in order: order.append(k)
        out.append(order.index(k) + 1)
    return "[" + ",".join(str(x) for x in sorted(out)) + "]"
body_pre, figtail = head.split("## Figure legends and figures", 1)
body_pre = re.sub(r"(?<![\w`(])\[(\d+(?:,\d+)*)\](?!\()", sub, body_pre)
head = body_pre + "## Figure legends and figures" + figtail
unused = [k for k in KEYS if k not in order]
# overrides: print-volume years (CrossRef gives the online year) and author lists CrossRef lacks (taken from the package documentation / PubMed volume)
OVR = {"petersen2012": {"year": 2012}, "stuart2011": {"year": 2011}, "transp_wo_pos": {"year": 2024}, "synth_est": {"year": 2025},
       "edelsbrunner2002": {"authors": ["Edelsbrunner H", "Letscher D", "Zomorodian A"]},
       "colditz1994": {"authors": ["Colditz GA", "Brewer TF", "Berkey CS", "Wilson ME", "Burdick E", "Fineberg HV", "Mosteller F"]}}
def fmt(k, n):
    r = dict(refs[k]); au = r.get("authors", [])
    if k in OVR: r.update({x: y for x, y in OVR[k].items() if x != "authors"}); au = OVR[k].get("authors", au)
    au = [re.sub(r"\s+", " ", a).strip() for a in au]
    a = ", ".join(au[:6]) + (", et al" if len(au) > 6 else "")
    j = re.sub(r"&amp;", "&", r.get("journal", "")); t = re.sub(r"\s+", " ", re.sub(r"&amp;", "&", r["title"])).strip().rstrip(".?")
    vol = r.get("volume"); iss = r.get("issue"); pg = r.get("page")
    loc = f"{r['year']}" + (f";{vol}" if vol else "") + (f"({iss})" if iss else "") + (f":{pg}" if pg else "")
    s = f"{n}. {a}. {t}. {j}. {loc}. doi:{r['doi']}"
    if r.get("pmid") and str(r["pmid"]).isdigit(): s += f". PMID:{r['pmid']}"
    if k == "fasy2014": s += ". arXiv:1303.7117"
    return s
reflines = [fmt(k, i + 1) for i, k in enumerate(order)]
tabs = open(os.path.join(R, "tables.md"), encoding="utf8").read().split("\n\n**Table")
t1 = tabs[0]; t2 = "**Table" + tabs[1]; t3 = "**Table" + tabs[2]
def split_cap(t):
    cap, tbl = t.split("\n\n", 1); return cap.strip(), tbl.strip()
(c1, T1), (c2, T2), (c3, T3) = split_cap(t1), split_cap(t2), split_cap(t3)
head = head.replace("{{TABLE1}}", c1 + "\n\n" + T1).replace("{{TABLE2}}", c2 + "\n\n" + T2).replace("{{TABLE3}}", c3 + "\n\n" + T3)
md = head + "## References\n\n" + "\n".join(reflines) + "\n" + refsec.split("{{REFERENCES}}", 1)[1]
open(os.path.join(P, "manuscript.md"), "w", encoding="utf8").write(md)
json.dump({"order": order, "unused": unused}, open(os.path.join(R, "ref_order.json"), "w"))
# ---- docx
doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
def runs(par, text):
    for tok in re.split(r"(\*\*[^*]+\*\*|`[^`]+`)", text):
        if not tok: continue
        if tok.startswith("**"): par.add_run(tok[2:-2]).bold = True
        elif tok.startswith("`"):
            r = par.add_run(tok[1:-1]); r.font.name = "Consolas"; r.font.size = Pt(9.5)
        else: par.add_run(tok)
lines = md.split("\n"); i = 0
while i < len(lines):
    ln = lines[i]
    if ln.startswith("# "): doc.add_heading(ln[2:], 0)
    elif ln.startswith("## "): doc.add_heading(ln[3:], 1)
    elif ln.startswith("### "): doc.add_heading(ln[4:], 2)
    elif ln.startswith("!["):
        m = re.match(r"!\[(.*)\]\((.*)\)", ln); alt, path = m.group(1), m.group(2)
        sh = doc.add_picture(os.path.join(P, path), width=Inches(6.3)); sh._inline.docPr.set("descr", alt); sh._inline.docPr.set("title", os.path.basename(path))
    elif ln.startswith("|"):
        rows = []
        while i < len(lines) and lines[i].startswith("|"):
            rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")]); i += 1
        rows = [r for r in rows if not all(re.fullmatch(r"-+", c) for c in r)]
        tb = doc.add_table(rows=len(rows), cols=len(rows[0])); tb.style = "Table Grid"
        for a, r in enumerate(rows):
            for b, c in enumerate(r):
                cell = tb.cell(a, b); cell.text = ""; runs(cell.paragraphs[0], c)
                for rr in cell.paragraphs[0].runs: rr.font.size = Pt(8); rr.bold = rr.bold or a == 0
        continue
    elif ln.startswith("- "): runs(doc.add_paragraph(style="List Bullet"), ln[2:])
    elif ln.strip(): runs(doc.add_paragraph(), ln)
    i += 1
doc.save(os.path.join(P, "manuscript.docx"))
print(len(order), "references; unused:", unused); print(len(md.split()), "words (all text incl tables)")
