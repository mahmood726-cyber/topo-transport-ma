"""Targeted novelty queries (field-restricted) on PubMed, arXiv, CrossRef; appended to results/novelty_search_log.md"""
import urllib.request, urllib.parse, json, datetime, re, os, time
HERE=os.path.dirname(os.path.abspath(__file__))
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-script/1.0"}),timeout=60).read().decode("utf8","replace")
L=["","# Targeted (field-restricted) queries","","Run: "+datetime.datetime.now().strftime("%d %B %Y %H:%M")+" (PC clock). Script: code/06_novelty_targeted.py.",""]
pm=['("persistent homology"[tiab] OR "topological data analysis"[tiab]) AND (transportab*[tiab] OR generaliz*[tiab] OR positivity[tiab] OR "causal inference"[tiab])',
    '("persistent homology"[tiab] OR "topological data analysis"[tiab]) AND ("meta-analysis"[tiab] OR "meta-regression"[tiab])',
    'positivity[ti] AND (transportab*[ti] OR generaliz*[ti]) AND (diagnostic*[tiab] OR "convex hull"[tiab] OR overlap[tiab])',
    '"convex hull"[tiab] AND (positivity[tiab] OR transportab*[tiab] OR generalizab*[tiab])']
for q in pm:
    j=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=10&term="+urllib.parse.quote(q)))
    ids=j["esearchresult"]["idlist"]; L.append(f"- PubMed `{q}`: {j['esearchresult']['count']} records")
    if ids:
        s=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="+",".join(ids)))
        for i in ids: L.append(f"  - PMID {i}: {s['result'][i]['title']} ({s['result'][i].get('pubdate','')})")
    time.sleep(0.5)
ax=['abs:"persistent homology" AND (abs:transportability OR abs:positivity OR abs:overlap OR abs:"causal inference")',
    'abs:"topological data analysis" AND (abs:"causal" OR abs:"treatment effect")',
    'abs:"persistent homology" AND abs:"meta-analysis"',
    'abs:"persistent homology" AND (abs:"covariate shift" OR abs:"support estimation" OR abs:"out-of-distribution")']
for q in ax:
    x=get("http://export.arxiv.org/api/query?max_results=10&search_query="+urllib.parse.quote(q))
    tot=re.search(r"totalResults[^>]*>(\d+)<",x); L.append(f"- arXiv `{q}`: {tot.group(1) if tot else '?'} records")
    for e in re.findall(r"<entry>.*?</entry>",x,re.S)[:10]:
        L.append("  - "+re.search(r"<id>http://arxiv.org/abs/([^<]+)</id>",e).group(1)+": "+re.sub(r"\s+"," ",re.search(r"<title>(.*?)</title>",e,re.S).group(1)))
    time.sleep(3)
for q in ["persistent homology causal inference overlap positivity","topological data analysis covariate overlap treatment effect","transportability positivity diagnostic meta-analysis effect modifier","topology effect modifier space meta-regression extrapolation"]:
    j=None
    for tr in range(4):
        try:
            j=json.loads(get("https://api.crossref.org/works?rows=8&select=DOI,title&query.title="+urllib.parse.quote(q))); break
        except Exception as ex:
            time.sleep(20)
    if j is None: L.append(f"- CrossRef title query `{q}`: FAILED after retries (HTTP 429)"); continue
    L.append(f"- CrossRef title query `{q}` (total {j['message']['total-results']}), top 8:")
    for it in j["message"]["items"]: L.append(f"  - {it['DOI']}: {(it.get('title') or [''])[0]}")
    time.sleep(0.5)
open(os.path.join(HERE,"..","results","novelty_search_log.md"),"a",encoding="utf8").write("\n".join(L))
sys=__import__("sys"); sys.stdout.reconfigure(encoding="utf8"); print("\n".join(L))
