"""Resolve every reference by DOI via CrossRef (title/authors/year/journal), PMID via PubMed esearch [aid], arXiv id via arXiv API.
Writes results/references_resolved.json. A mismatch of the expected title keyword is flagged."""
import urllib.request, urllib.parse, json, os, re, time, sys
HERE=os.path.dirname(os.path.abspath(__file__))
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-script/1.0 (mailto:none)"}),timeout=60).read().decode("utf8","replace")
REFS=[ # key, doi, expected keyword in title
("fasy2014","10.1214/14-AOS1252","confidence sets"),
("edelsbrunner2002","10.1007/s00454-002-2885-2","topological persistence"),
("carlsson2009","10.1090/S0273-0979-09-01249-X","topology and data"),
("chazal2021","10.3389/frai.2021.667963","topological data analysis"),
("bauer2021","10.1007/s41468-021-00071-5","ripser"),
("tralie2018","10.21105/joss.00925","ripser"),
("maria2014","10.1007/978-3-662-44199-2_28","gudhi"),
("viechtbauer2010","10.18637/jss.v036.i03","metafor"),
("morris2019","10.1002/sim.8086","simulation"),
("westreich2010","10.1093/aje/kwp436","positivity"),
("petersen2012","10.1177/0962280210386207","positivity"),
("king2006","10.1093/pan/mpj004","counterfactuals"),
("dahabreh2020","10.1002/sim.8426","extending inferences"),
("stuart2011","10.1111/j.1467-985X.2010.00673.x","propensity"),
("tipton2013","10.3102/1076998612441947","generalizations"),
("berkey1995","10.1002/sim.4780140406","random-effects regression"),
("thompson2002","10.1002/sim.1187","meta-regression"),
("colditz1994","10.1001/jama.1994.03510330076038","bcg"),
("bangertdrowns2004","10.3102/00346543074001029","writing-to-learn"),
("kalaian1996","10.1037/1082-989X.1.3.227","multivariate"),
("tannersmith2016","10.1007/s40865-016-0026-5","robust variance"),
("transp_wo_pos","10.1097/ede.0000000000001677","without positivity"),
("synth_est","10.1093/jrsssa/qnae084","synthesis estimators"),
("nearviol","10.1002/bimj.202000323","near-violation"),
("overlapw","10.1002/bimj.202300156","overlap weights"),
("tnma","10.1097/ede.0000000000000475","network meta-analysis"),
]
out={}
for key,doi,kw in REFS:
    r={"doi":doi}
    for t in range(4):
        try:
            m=json.loads(get("https://api.crossref.org/works/"+urllib.parse.quote(doi)))["message"]
            r.update(title=re.sub(r"<[^>]+>","",(m.get("title") or [""])[0]), journal=(m.get("container-title") or [""])[0],
              year=(m.get("issued",{}).get("date-parts",[[None]])[0][0]), volume=m.get("volume"), issue=m.get("issue"), page=m.get("page"),
              authors=[(a.get("family","")+" "+"".join(w[0] for w in a.get("given","").replace("-"," ").split())) for a in m.get("author",[])])
            r["kw_ok"]= kw.lower() in r["title"].lower(); r["crossref"]="resolved"; break
        except Exception as e:
            r["crossref"]="ERROR "+str(e)[:60]; time.sleep(8)
    try:
        j=json.loads(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&term="+urllib.parse.quote(doi+"[aid]")))
        r["pmid"]=(j["esearchresult"]["idlist"] or [None])[0]
    except Exception as e: r["pmid"]="ERROR"
    out[key]=r; time.sleep(0.4)
x=get("http://export.arxiv.org/api/query?id_list=1303.7117")
out["fasy2014"]["arxiv"]={"id":"1303.7117","title":re.sub(r"\s+"," ",re.search(r"<entry>.*?<title>(.*?)</title>",x,re.S).group(1))}
json.dump(out,open(os.path.join(HERE,"..","results","references_resolved.json"),"w"),indent=1)
for k,v in out.items(): print(k, v.get("crossref"), v.get("kw_ok"), v.get("year"), v.get("pmid"), "|", (v.get("title") or "")[:90], "|", ", ".join(v.get("authors",[])[:2]))
