"""Small helpers for NCBI E-utilities and the ENA portal (standard library only)."""
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"


def post(url, params, timeout=300, tries=5):
    """POST form data and return the response bytes; retried with back-off."""
    data = urllib.parse.urlencode(params, doseq=True).encode()
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, data, timeout=timeout) as f:
                return f.read()
        except Exception as e:
            print("retry %d: %s" % (attempt + 1, e), file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("request failed: " + url)


def esearch(db, term):
    """History handle and count of a query: (webenv, query_key, count)."""
    x = post(EUTILS + "esearch.fcgi", {"db": db, "term": term,
                                       "usehistory": "y", "retmax": 0})
    root = ET.fromstring(x)
    return (root.findtext("WebEnv"), root.findtext("QueryKey"),
            int(root.findtext("Count")))


def efetch_history(db, webenv, key, start, n, rettype):
    return post(EUTILS + "efetch.fcgi",
                {"db": db, "WebEnv": webenv, "query_key": key,
                 "retstart": start, "retmax": n, "rettype": rettype,
                 "retmode": "text"}).decode("utf-8", "replace")


def efetch_ids(db, ids, rettype):
    return post(EUTILS + "efetch.fcgi", {"db": db, "id": ",".join(ids),
                "rettype": rettype, "retmode": "text"}).decode("utf-8", "replace")


def accessions_to_uids(accessions, batch=200):
    """{accession.version: uid} for nuccore accessions."""
    out = {}
    for i in range(0, len(accessions), batch):
        b = accessions[i:i + batch]
        x = post(EUTILS + "esearch.fcgi", {"db": "nuccore", "retmax": 1000,
                 "term": " OR ".join(a + "[accn]" for a in b)})
        uids = [e.text for e in ET.fromstring(x).findall("IdList/Id")]
        x = post(EUTILS + "esummary.fcgi", {"db": "nuccore", "id": ",".join(uids)})
        for d in ET.fromstring(x).iter("DocumentSummary"):
            out[d.findtext("AccessionVersion") or d.findtext("Caption")] = d.get("uid")
        time.sleep(0.4)
    return out


def elink_counts(dbfrom, db, uids, batch=100):
    """{uid: number of links into db}, one id= per input so links stay per id."""
    out = {}
    for i in range(0, len(uids), batch):
        b = uids[i:i + batch]
        x = post(EUTILS + "elink.fcgi", [("dbfrom", dbfrom), ("db", db)] +
                 [("id", u) for u in b])
        for ls in ET.fromstring(x).findall("LinkSet"):
            out[ls.findtext("IdList/Id")] = len(ls.findall("LinkSetDb/Link"))
        time.sleep(0.4)
    return out


ENA_FIELDS = ("run_accession,experiment_accession,sample_accession,"
              "secondary_sample_accession,sample_alias,library_name,"
              "library_strategy,library_selection,library_layout,"
              "instrument_platform,instrument_model,read_count,fastq_ftp")


def ena_runs(accession):
    """Runs of a project or sample (ENA), as a list of dicts."""
    q = urllib.parse.urlencode({"accession": accession, "result": "read_run",
                                "fields": ENA_FIELDS, "format": "tsv"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(ENA + "?" + q, timeout=120) as f:
                lines = f.read().decode().splitlines()
            break
        except Exception as e:
            print("retry %s: %s" % (accession, e), file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    else:
        return []
    if len(lines) < 2:
        return []
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:]]


def qualifier(record, name):
    m = re.search(r'/%s="(.*?)"' % name, record, re.S)
    return " ".join(m.group(1).split()) if m else ""
