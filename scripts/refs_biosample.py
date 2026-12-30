"""Get host / isolation source for the reference genomes from NCBI BioSample (small XML, ~160 requests).
Run: python3 -I refs_biosample.py        (needs refs/ref_list.tsv)
Writes refs/biosample_meta.tsv: biosample host isolation_source isolation_type class
class = human_clinical | human_stool | human_unspecified | animal | food | environment | unknown  (rules in classify(); raw text kept)"""
import csv, re, sys, time, urllib.request, urllib.parse, xml.etree.ElementTree as ET
B="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url):
    for k in range(4):
        try: return urllib.request.urlopen(url,timeout=60).read().decode()
        except Exception as e: time.sleep(2+3*k)
    raise SystemExit("request failed: "+url[:120])
HUM=re.compile(r"homo sapiens|human|patient",re.I)
STOOL=re.compile(r"stool|fec|faec|gut|intestin|colon|cecum|caecum|manure",re.I)
CLIN=re.compile(r"\b(?:blood|urin|sputum|wound|clinic|hospital|csf|cerebro|swab|abscess|bronch|tissue|biops|pus|throat|vagin|catheter|patient|infection|liver|bone|secretion|respiratory|nare|nasal|skin|ear|eye|peritone|pleural|joint|lung|kidney|isolate from human)",re.I)
FOOD=re.compile(r"food|meat|milk|cheese|chicken breast|ground beef|pork chop|egg|vegetable|lettuce|spinach|produce|fish|shrimp|seafood|carcass|sausage|retail|sprout|fruit",re.I)
ANIM=re.compile(r"\b(bovine|cattle|cow|calf|calves|pig|swine|porcine|piglet|chicken|poultry|turkey|dog|canine|cat|feline|horse|equine|sheep|ovine|goat|duck|bird|avian|rabbit|rodent|mouse|rat|wild)s?\b",re.I)
ENV=re.compile(r"water|soil|sewage|wastewater|environ|enviro|river|lake|sediment|surface|farm|sink|drain|wwtp|effluent|enclosure|railing",re.I)
MISSING=re.compile(r"(?i)missing|not (collected|applicable|available.*)|na|n/a|unknown|none|not provided|restricted access|")
def classify(host,src,typ):
    # Without a host entry, a sample is called human only when its text names a human;
    # clinical-looking words alone (swab, liver, hospital) do not make it human.
    h,s,t=host.strip(),src.strip(),typ.strip()
    if MISSING.fullmatch(h): h=""
    if MISSING.fullmatch(s): s=""
    if HUM.search(h):
        if STOOL.search(s) and not re.search("clinic",t,re.I): return "human_stool"
        return "human_clinical" if (CLIN.search(s) or re.search("clinical",t,re.I)) else "human_unspecified"
    if h: return "food" if FOOD.search(s) else "animal"
    if FOOD.search(s): return "food"
    if ANIM.search(s): return "animal"
    if ENV.search(s) and not HUM.search(s): return "environment"
    if HUM.search(s): return "human_stool" if STOOL.search(s) else ("human_clinical" if CLIN.search(s) else "human_unspecified")
    return "unknown"
def parse(xmltext):
    out={}
    root=ET.fromstring(xmltext)
    for bs in root.iter("BioSample"):
        acc=bs.get("accession"); a={}
        for at in bs.iter("Attribute"):
            n=at.get("harmonized_name") or at.get("attribute_name"); a[n]=(at.text or "").strip()
        out[acc]=(a.get("host",""),a.get("isolation_source",""),a.get("isolation_type",""))
    return out
def main():
    ids=sorted({r["biosample"] for r in csv.DictReader(open("refs/ref_list.tsv"),delimiter="\t") if r["biosample"].startswith("SAM")})
    res={}
    for i in range(0,len(ids),100):
        chunk=ids[i:i+100]
        term=" OR ".join(c+"[Accession]" for c in chunk)
        s=get(B+"esearch.fcgi?db=biosample&retmax=200&term="+urllib.parse.quote(term))
        uids=re.findall(r"<Id>(\d+)</Id>",s); time.sleep(0.4)
        if not uids: continue
        x=get(B+"efetch.fcgi?db=biosample&retmode=xml&id="+",".join(uids)); time.sleep(0.4)
        res.update(parse(x))
        print(i+len(chunk),"of",len(ids),file=sys.stderr)
    with open("refs/biosample_meta.tsv","w") as o:
        o.write("biosample\thost\tisolation_source\tisolation_type\tclass\n")
        for b in ids:
            h,s,t=res.get(b,("","",""))
            o.write("\t".join([b,h,s,t,classify(h,s,t)])+"\n")
    import collections
    print(collections.Counter(classify(*res.get(b,("","",""))) for b in ids))
def relabel():
    import collections
    rows=list(csv.DictReader(open("refs/biosample_meta.tsv"),delimiter="\t"))
    with open("refs/biosample_meta.tsv","w") as o:
        o.write("biosample\thost\tisolation_source\tisolation_type\tclass\n")
        for r in rows:
            o.write("\t".join([r["biosample"],r["host"],r["isolation_source"],r["isolation_type"],classify(r["host"],r["isolation_source"],r["isolation_type"])])+"\n")
    print(collections.Counter(classify(r["host"],r["isolation_source"],r["isolation_type"]) for r in rows))
if __name__=="__main__": relabel() if len(sys.argv)>1 and sys.argv[1]=="relabel" else main()
