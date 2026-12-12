"""Fetch ALL titles of the two broad targeted queries (PubMed 67, arXiv 131) and flag title keyword hits; append to novelty log."""
import urllib.request, urllib.parse, json, re, os, time, datetime
HERE=os.path.dirname(os.path.abspath(__file__))
def get(u): return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-script/1.0"}),timeout=90).read().decode("utf8","replace")
KW=re.compile(r"transportab|generali[sz]ab|generali[sz]ing|positivity|overlap|treatment effect|causal|meta-analy|meta-regress|extrapolat|external validity|target population",re.I)
L=["","# Title screening of the broad targeted queries","","Run: "+datetime.datetime.now().strftime("%d %B %Y %H:%M")+" (PC clock). Script: code/06b_screen_titles.py. Keyword filter on titles: "+KW.pattern,""]
q='("persistent homology"[tiab] OR "topological data analysis"[tiab]) AND (transportab*[tiab] OR generaliz*[tiab] OR positivity[tiab] OR "causal inference"[tiab])'
j=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=200&term="+urllib.parse.quote(q)))
ids=j["esearchresult"]["idlist"]; s=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="+",".join(ids)))
hits=[(i,s["result"][i]["title"]) for i in ids if KW.search(s["result"][i]["title"])]
L.append(f"PubMed: {len(ids)} titles fetched; {len(hits)} with a keyword hit in the title:"); L+= [f"- PMID {i}: {t}" for i,t in hits]
time.sleep(3)
q='abs:"persistent homology" AND (abs:transportability OR abs:positivity OR abs:overlap OR abs:"causal inference")'
x=get("http://export.arxiv.org/api/query?max_results=200&search_query="+urllib.parse.quote(q))
ent=re.findall(r"<entry>.*?</entry>",x,re.S); T=[(re.search(r"<id>http://arxiv.org/abs/([^<]+)</id>",e).group(1),re.sub(r"\s+"," ",re.search(r"<title>(.*?)</title>",e,re.S).group(1))) for e in ent]
hits=[(i,t) for i,t in T if KW.search(t)]
L.append(f"arXiv: {len(T)} titles fetched; {len(hits)} with a keyword hit in the title:"); L+= [f"- {i}: {t}" for i,t in hits]
open(os.path.join(HERE,"..","results","novelty_search_log.md"),"a",encoding="utf8").write("\n".join(L)+"\n")
import sys; sys.stdout.reconfigure(encoding="utf8"); print("\n".join(L))
