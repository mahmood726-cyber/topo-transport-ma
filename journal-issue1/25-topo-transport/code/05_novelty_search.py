"""Novelty search: PubMed (E-utilities), CrossRef, arXiv. Logs queries, dates, counts and top titles to results/novelty_search_log.md"""
import urllib.request, urllib.parse, json, datetime, re, os, time
HERE=os.path.dirname(os.path.abspath(__file__))
def get(u):
    r=urllib.request.Request(u,headers={"User-Agent":"research-script/1.0"})
    return urllib.request.urlopen(r,timeout=60).read().decode("utf8","replace")
Q=["persistent homology positivity","topological data analysis transportability","persistent homology generalizability trial target population",
   "persistent homology meta-analysis","topological data analysis causal inference overlap","convex hull positivity violation causal inference",
   "positivity violation transportability diagnostic","extrapolation convex hull covariate shift generalizability"]
lines=["# Novelty search log","","Run: "+datetime.datetime.now().strftime("%d %B %Y %H:%M")+" (PC clock). Script: code/05_novelty_search.py.",""]
for q in Q:
    lines.append(f"## Query: {q}")
    try:
        j=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=8&term="+urllib.parse.quote(q)))
        ids=j["esearchresult"]["idlist"]; lines.append(f"- PubMed (all fields): {j['esearchresult']['count']} records; first ids {ids}")
        if ids:
            s=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="+",".join(ids)))
            for i in ids: lines.append(f"  - PMID {i}: {s['result'][i]['title']} ({s['result'][i].get('pubdate','')})")
    except Exception as e: lines.append(f"- PubMed error {e}")
    time.sleep(0.5)
    try:
        j=json.loads(get("https://api.crossref.org/works?rows=6&select=DOI,title,issued&query.bibliographic="+urllib.parse.quote(q)))
        lines.append(f"- CrossRef top 6 (relevance-ranked, total {j['message']['total-results']}):")
        for it in j["message"]["items"]: lines.append(f"  - {it['DOI']}: {(it.get('title') or [''])[0]}")
    except Exception as e: lines.append(f"- CrossRef error {e}")
    time.sleep(0.5)
    try:
        x=get("http://export.arxiv.org/api/query?max_results=6&search_query=all:"+urllib.parse.quote('"'+q+'"') if False else "http://export.arxiv.org/api/query?max_results=6&search_query=all:"+urllib.parse.quote(q))
        tot=re.search(r"totalResults[^>]*>(\d+)<",x); lines.append(f"- arXiv (all fields) total {tot.group(1) if tot else '?'}; top:")
        for e in re.findall(r"<entry>.*?</entry>",x,re.S)[:6]:
            lines.append("  - "+re.search(r"<id>http://arxiv.org/abs/([^<]+)</id>",e).group(1)+": "+re.sub(r"\s+"," ",re.search(r"<title>(.*?)</title>",e,re.S).group(1)))
    except Exception as e: lines.append(f"- arXiv error {e}")
    time.sleep(3); lines.append("")
open(os.path.join(HERE,"..","results","novelty_search_log.md"),"w",encoding="utf8").write("\n".join(lines))
print("\n".join(lines))
