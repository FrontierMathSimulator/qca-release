"""Build the QCA collection from papers/<slug>/paper/manuscript.qmd."""
from __future__ import annotations

import argparse
from ipaddress import ip_address
from concurrent.futures import ThreadPoolExecutor
from html import escape
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import urlsplit
import zipfile

from ruamel.yaml import YAML

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
SHARED = ROOT / "shared"
LICENSE = "https://creativecommons.org/publicdomain/zero/1.0/"
QUARTO_VERSION = "1.10.18"
REPOSITORY = "https://github.com/FrontierMathSimulator/qca-release"


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data.strip() + "\n", encoding="utf-8", newline="\n")


def read(path):
    return path.read_text(encoding="utf-8-sig")


def base_url():
    base = os.getenv("PUBLICATION_URL", "").strip()
    if not base and os.getenv("REQUIRE_PUBLICATION_URL") == "1":
        raise ValueError("PUBLICATION_URL is required for deployment")
    if not base:
        return "./"
    url = urlsplit(base)
    if url.scheme not in {"http","https"} or not url.netloc or url.query or url.fragment:
        raise ValueError("Use an absolute HTTP(S) collection URL without query or fragment")
    host = (url.hostname or "").rstrip(".").lower()
    if not host or url.username is not None or url.password is not None or any(c.isspace() for c in base):
        raise ValueError("Invalid publication host")
    try:
        addr = ip_address(host)
    except ValueError:
        addr = None
    if (host == "localhost" or host.endswith(".localhost")
            or (addr is not None and not addr.is_global)):
        raise ValueError("PUBLICATION_URL must be public. Omit it for a portable local build.")
    return base.rstrip("/") + "/"


# Citeproc with AMS and Typst interpret citation suffixes differently.
# Preserve the locator as ordinary text on the temporary rendering copy.
LOCATOR = re.compile(r"\[(@[\w:-]+),\s+([^\]\n;]+)\]")

def preserve_locators(source):
    def render_ref(match):
        label, detail = match.groups()
        if not detail.startswith("("):
            detail = "(" + detail + ")"
        return "[" + label + "] " + detail
    return LOCATOR.sub(render_ref, source)


def catalogue():
    items = {}
    for path in sorted((ROOT/"papers").glob("*/paper/manuscript.qmd")):
        slug = path.parents[1].name
        if not re.fullmatch("[a-z0-9]+(-[a-z0-9]+)*", slug):
            raise ValueError(slug)
        meta = YAML(typ="safe",pure=True).load(read(path).split("---",2)[1])
        if meta["author"]!="John Doe" or meta["license"]!="CC0 1.0 Universal":
            raise ValueError(f"Missing publication metadata for {slug}")
        meta.update(slug=slug, source=path, key="Doe"+slug.title().replace("-",""))
        items[slug] = meta
    if len({m["key"] for m in items.values()}) != len(items):
        raise ValueError("Duplicate bibliography key from slug")
    if not items or len({m['collection-order'] for m in items.values()})!=len(items):
        raise ValueError("Missing papers or duplicate collection numbers")
    return dict(sorted(items.items(),key=lambda p:p[1]["collection-order"]))


def cff(m):
    family,given = m["author"].split(" ")[::-1]
    auth=[{"family-names":family,"given-names":given}]
    data={"cff-version":"1.2.0","message":"Please cite the article in preferred-citation.",
          "title":m["title"]+" Reproducibility Package","type":"software","authors":auth,
          "version":m["version"],"date-released":m["date"],"license":"CC0-1.0",
          "abstract":m["description"],"keywords":m["keywords"],
          "preferred-citation":{"type":"article","authors":auth,"title":m["title"],
                                "date-published":m["date"],"abstract":m["description"]}}
    return as_yaml(data)


def as_yaml(data):
    import io
    y=YAML()
    y.representer.ignore_aliases=lambda *args: True
    buf=io.StringIO()
    y.width=10000
    y.indent(mapping=2,sequence=4,offset=2)
    y.dump(data,buf)
    return buf.getvalue()


def root_cff(items):
    return as_yaml({"cff-version":"1.2.0","message":"Cite individual papers using their CITATION.cff files.",
                    "title":"Quantum Cellular Automata and Fusion Chains","type":"software",
                    "authors":[{"family-names":"Doe","given-names":"John"}],
                    "date-released":max(p["date"] for p in items.values()),
                    "license":"CC0-1.0","repository-code":REPOSITORY})


def readme_with_catalogue(items):
    """Keep the GitHub index synchronized with manuscript titles and paths."""
    prefix = "<!-- papers:start -->"
    suffix = "<!-- papers:end -->"
    current = read(ROOT / "README.md")
    if current.count(prefix) != 1 or current.count(suffix) != 1:
        raise ValueError("Missing collection markers in README.md")
    left, rest = current.split(prefix)
    _, right = rest.split(suffix)
    lines = ["| Article | Source | Citation |", "|---|---|---|"]
    for slug, m in items.items():
        path = f"papers/{slug}"
        lines.append(f"| {m['title']} | [Manuscript]({path}/paper/manuscript.qmd) | [CFF]({path}/CITATION.cff) |")
    return left + prefix + "\n" + "\n".join(lines) + "\n" + suffix + right


def metadata(items, check=False):
    files={ROOT/"CITATION.cff":root_cff(items),ROOT/"README.md":readme_with_catalogue(items)}
    for m in items.values():
        files[m["source"].parents[1]/"CITATION.cff"]=cff(m)
    for path,body in files.items():
        if check:
            if not path.exists() or read(path).strip()!=body.strip():
                raise ValueError(f"Refresh citation metadata with scripts/publish.py --metadata ({path.name})")
        elif not path.exists() or read(path).strip()!=body.strip():
            save(path,body)


def head(m, url):
    title=m["title"]
    description=m["description"]
    author=m["author"]
    date=str(m["date"])
    props={"citation_author":", ".join(reversed(author.split())),"citation_title":title,
           "citation_publication_date":date,"citation_pdf_url":url+"paper.pdf",
           "citation_abstract_html_url":url,"citation_language":"en",
           "citation_keywords":", ".join(m["keywords"])}
    tags=[f'<meta name="{k}" content="{escape(v)}">' for k,v in props.items()]
    og={"type":"article","title":title,"description":description,"url":url}
    tags.extend(f'<meta property="og:{k}" content="{escape(v)}">' for k,v in og.items())
    tags.append(f'<link rel="canonical" href="{escape(url)}">')
    tags.append(f'<link rel="license" href="{LICENSE}">')
    obj={"@context":"https://schema.org","@type":"ScholarlyArticle",
         "headline":title,"author":{"@type":"Person","name":author},"version":m["version"],
         "datePublished":date,"license":LICENSE,"url":url,"description":description,
         "keywords":m["keywords"],"encoding":{"@type":"MediaObject",
         "contentUrl":url+"paper.pdf","encodingFormat":"application/pdf"}}
    tags.append('<script type="application/ld+json">\n'+json.dumps(obj,ensure_ascii=False,indent=2).replace("</","<\\/")+'\n</script>')
    return "\n".join(tags)


def paper_bib(items, m, base):
    source=read(m["source"])
    entries=[]
    for other in items.values():
        if not re.search(r"@"+other['key']+r"\b",source):
            continue
        url = ("../"+other["slug"]+"/index.html" if base=="./" else base+other["slug"]+"/")
        entries.append("@misc{"+other["key"]+",\n  author = {Doe, John},\n  title = {{"
                       +other["title"]+"}},\n  year = {"+str(other["date"])[:4]+"},\n  url = {"
                       +url+"}\n}")
    return "\n\n".join(entries) or "% No additional collection references."


def quarto_path():
    binary=os.environ.get("QUARTO_BIN")
    local=ROOT/".tools"/("quarto-"+QUARTO_VERSION)/"bin"/("quarto.exe" if os.name=="nt" else "quarto")
    binary=binary or (str(local) if local.is_file() else shutil.which("quarto"))
    if not binary:
        raise SystemExit("Install Quarto "+QUARTO_VERSION+" or set QUARTO_BIN.")
    version=subprocess.check_output([binary,"--version"],text=True).strip()
    if version!=QUARTO_VERSION:
        raise SystemExit(f"Expected Quarto {QUARTO_VERSION}, found {version}.")
    return binary


def render(m, items, base, binary):
    slug=m["slug"]
    print(f"Building {slug}",flush=True)
    src=m["source"].parent
    dest=DOCS/slug
    with tempfile.TemporaryDirectory(prefix="qca-") as tmp:
        work=Path(tmp)
        paper=work/"paper"
        paper.mkdir()
        shutil.copy2(ROOT/"_quarto.yml",work)
        for filename in ("paper.css","american-mathematical-society.csl"):
            shutil.copy2(SHARED/filename,paper)
        shutil.copytree(SHARED/"fonts",paper/"fonts")
        for filename in ("references.bib","manuscript.qmd"):
            shutil.copy2(src/filename,paper)
        text = preserve_locators(read(m["source"]))
        save(paper/"manuscript.qmd", text)
        save(paper/"html-head.html",head(m, "./" if base=="./" else base+slug+"/"))
        save(paper/"collection.bib",paper_bib(items,m,base))
        site=work/"docs"
        site.mkdir()
        def quarto(fmt,output):
            args=[binary,"render","paper/manuscript.qmd","--to",fmt,"--output",output]
            if fmt!="typst":
                args+=["--output-dir","docs"]
            result=subprocess.run(args,cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                  text=True,encoding="utf-8",errors="replace")
            log=result.stdout
            if result.returncode or re.search(r"Could not convert TeX math|citation .+ not found|Unable to resolve crossref",log,re.I):
                raise RuntimeError(f"{slug} {fmt}\n{log[-3500:]}")
            for line in log.splitlines():
                if "WARNING" in line:
                    print(slug,fmt,line)
        quarto("html","index.html")
        quarto("typst","main.pdf")
        # Quarto's GFM writer omits the front matter abstract.
        before,meta,body=text.split("---",2)
        save(paper/"manuscript.qmd",before+"---"+meta+"---\n\n## Abstract\n\n"+m["abstract"].strip()+"\n"+body)
        quarto("gfm","paper.md")
        if base == "./":
            # Citeproc treats a relative BibTeX URL as a host and prepends HTTPS.
            for edition in (site/"index.html",site/"paper.md"):
                body = read(edition)
                for sibling in items:
                    rel = f"../{sibling}/index.html"
                    body = body.replace("https://" + rel, rel)
                save(edition,body)
        shutil.copy2(m["source"],paper/"manuscript.qmd")
        # Assemble only the named files and assets in the publication directory.
        dest.mkdir(parents=True,exist_ok=True)
        for name in ("index.html","paper.md"):
            shutil.copy2(site/name,dest/name)
        for asset in ("manuscript_files","index_files"):
            for path in (site/"paper"/asset,site/asset):
                if path.is_dir():
                    shutil.copytree(path,dest/asset,dirs_exist_ok=True)
        shutil.copy2(paper/"paper.css",dest)
        shutil.copytree(paper/"fonts",dest/"fonts",dirs_exist_ok=True)
        shutil.copy2(work/"main.pdf",dest/"paper.pdf")
        shutil.copy2(work/"main.pdf",src/"main.pdf")
        shutil.copytree(paper,dest/"paper",dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns("*.typ","*.pdf","*.html.tmp","*_files"))
        save(dest/"CITATION.cff",cff(m))
        print(f"Built {slug}",flush=True)

def catalogue_page(items, base):
    sections=[]
    cards=[]
    for slug,m in items.items():
        title=escape(m["title"])
        links=[("HTML","index.html"),("PDF","paper.pdf"),("Plain Markdown","paper.md"),
               ("Quarto source","paper/manuscript.qmd"),("Citation","CITATION.cff")]
        cards.append({"@type":"ListItem","position":len(cards)+1,
                      "item":{"@type":"ScholarlyArticle","name":m["title"],"url":base+slug+"/",
                              "author":{"@type":"Person","name":m["author"]},
                              "datePublished":str(m["date"]),"license":LICENSE}})
        nav="".join(f'<a href="{slug}/{path}">{text}</a>' for text,path in links)
        sections.append(f'''<article>
  <h3><a href="{slug}/index.html">{title}</a></h3>
  <p class="metadata">{escape(m["author"])} · <time datetime="{m["date"]}">{m["date"].strftime("%B %d, %Y")}</time></p>
  <p>{escape(m["description"])}</p>
  <p class="links">{nav}</p>
</article>''')
    site_title="Quantum Cellular Automata and Fusion Chains"
    listing="\n".join(sections)
    schema=json.dumps({"@context":"https://schema.org","@type":"CollectionPage",
                       "url":base,"name":site_title,"license":LICENSE,
                       "mainEntity":{"@type":"ItemList","itemListElement":cards}},
                      ensure_ascii=False,indent=2).replace("</","<\\/")
    save(DOCS/"index.html",f'''<!doctype html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{site_title} — Frontier Math Simulator</title>
<meta name="author" content="John Doe">
<meta name="description" content="Mathematics publications and reproducibility materials by John Doe.">
<link rel="stylesheet" href="styles.css">
<meta property="og:type" content="website">
<meta property="og:title" content="{site_title}">
<meta property="og:url" content="{escape(base)}">
<meta property="og:description" content="Mathematics publications and reproducibility materials by John Doe.">
<meta property="og:site_name" content="Frontier Math Simulator">
<script type="application/ld+json">{schema}</script>
<link rel="canonical" href="{escape(base)}">
<link rel="license" href="{LICENSE}">
</head><body>
<header><a href="https://frontiermathsimulator.github.io/">Frontier Math Simulator</a>
<h1>{site_title}</h1>
<p>John Doe</p>
<p class="links"><a href="sources.zip">Publication sources</a>
<a href="reproducibility/index.html">Reproducibility</a><a href="{REPOSITORY}">Repository</a></p></header>
<main><h2>Publications</h2>
{listing}
</main><footer>Original works are dedicated to the public domain under
<a href="{LICENSE}">CC0 1.0 Universal</a>. <a href="THIRD_PARTY_NOTICES.md">Third-party notices</a></footer>
</body></html>''')
    shutil.copy2(SHARED/"catalogue.css",DOCS/"styles.css")
    urls=[(base,max(m["date"] for m in items.values()))]
    for slug,m in items.items():
        urls.extend((base+slug+"/"+end,m["date"]) for end in ("","paper.pdf","paper.md"))
    save(DOCS/"sitemap.xml",'<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
         +"\n".join(f'<url><loc>{escape(url)}</loc><lastmod>{date}</lastmod></url>' for url,date in urls)
         +'\n</urlset>')
    save(DOCS/"robots.txt","User-agent: *\nAllow: /\nSitemap: "+base+"sitemap.xml")
    (DOCS/".nojekyll").touch()


def package(items):
    # Only project sources, pinned manifests and publication assets enter the ZIP.
    files=[ROOT/name for name in ["README.md","LICENSE","CITATION.cff","THIRD_PARTY_NOTICES.md",
           "_quarto.yml","requirements.txt","requirements.lock",".gitignore",".gitattributes"]]
    for folder in ("scripts","reproducibility","shared",".github/workflows"):
        files.extend(p for p in (ROOT/folder).rglob("*") if p.is_file() and
                     not any(part.startswith(".") or part in {"results","__pycache__"} for part in p.relative_to(ROOT/folder).parts)
                     and p.suffix in {".sh",".ps1",".py",".json",".md",".ttf",".txt",".csl",".css",".yml"})
    for m in items.values():
        src=m["source"]
        files.extend([src,src.with_name("references.bib"),src.parents[1]/"CITATION.cff"])
    with zipfile.ZipFile(DOCS/"sources.zip","w",compression=zipfile.ZIP_DEFLATED) as archive:
        for p in sorted(files):
            rel=p.relative_to(ROOT)
            archive.write(p,rel.as_posix())
            if rel.parts[0] in {"reproducibility","scripts"} or (len(rel.parts)==1 and not rel.name.startswith(".")):
                target=DOCS/rel
                target.parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(p,target)
    for slug in items:
        location=DOCS/slug
        if not (location/"index.html").exists():
            continue
        for name in ("LICENSE","THIRD_PARTY_NOTICES.md"):
            shutil.copy2(ROOT/name,location/name)
        d=location/"reproducibility"
        d.mkdir(exist_ok=True)
        for name in ("README.md","MANIFEST.md"):
            shutil.copy2(ROOT/"reproducibility"/name,d/name)
    # Serve navigable indexes even on hosts without directory listings.
    rep=DOCS/"reproducibility"
    for directory in [rep,*sorted(p for p in rep.rglob("*") if p.is_dir())]:
        prefix="../"*len(directory.relative_to(DOCS).parts)
        entries=[]
        for p in sorted(directory.iterdir()):
            if p.name=="index.html":
                continue
            label=escape(p.name)+("/" if p.is_dir() else "")
            href=label+("index.html" if p.is_dir() else "")
            entries.append(f'<li><a href="{href}">{label}</a></li>')
        save(directory/"index.html",f'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>Reproducibility</title>
<link rel="stylesheet" href="{prefix}styles.css"></head>
<body><main><a href="{prefix}index.html">Publications</a><h1>{directory.relative_to(DOCS).as_posix()}</h1>
<p><a href="{prefix}sources.zip">Download all sources and calculations</a></p>
<ul>{"".join(entries)}</ul></main></body></html>''')


def bundle(items):
    """Package the readable editions with styles, links and a copy of the sources."""
    directory = ROOT / "results"
    directory.mkdir(exist_ok=True)
    target = directory / "qca-release-editions.zip"
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(DOCS.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(DOCS)
            if len(rel.parts)>1 and rel.parts[0] not in {*items, "reproducibility", "scripts"}:
                continue
            archive.write(path, rel.as_posix())
    print(f"Packaged {target}")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("papers",nargs="*",help="Publication directories, or omit to build all")
    ap.add_argument("--jobs",type=int,default=2)
    ap.add_argument("--bundle",action="store_true",help="Also produce results/qca-release-editions.zip")
    ap.add_argument("--list",action="store_true",help="List the articles and build names")
    ap.add_argument("--metadata",action="store_true",help="Refresh the source citation files only")
    args=ap.parse_args()
    items=catalogue()
    if args.list:
        for slug,m in items.items():
            print(f"{slug:30} {m['title']}")
        return
    if args.metadata:
        metadata(items)
        return
    if os.getenv("REQUIRE_PUBLICATION_URL") == "1" and args.papers:
        ap.error("Pages deployment requires the complete collection")
    if args.bundle and args.papers:
        ap.error("Use --bundle with the entire collection")
    names=list(dict.fromkeys(args.papers or items))
    if args.jobs<1 or set(names)-items.keys():
        ap.error("Use positive --jobs and select from "+", ".join(items))
    binary=quarto_path()
    base=base_url()
    DOCS.mkdir(exist_ok=True)
    metadata(items, check=bool(os.getenv("CI")))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(lambda name:render(items[name],items,base,binary),names))
    ready={slug:m for slug,m in items.items() if (DOCS/slug/"index.html").is_file()}
    catalogue_page(ready,base)
    package(items)
    if args.bundle:
        bundle(items)
    print(f"Collection built at {DOCS} ({len(ready)} papers).")


if __name__=="__main__":
    main()
