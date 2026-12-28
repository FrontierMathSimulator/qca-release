"""Check that the generated publication files agree with the collection metadata."""
import argparse
import re
import unicodedata
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit
import zipfile

from cffconvert import Citation
from pypdf import PdfReader

from publish import ROOT, DOCS, catalogue, metadata, read, LICENSE, base_url, LOCATOR


class Page(HTMLParser):
    def __init__(self, source):
        super().__init__()
        self.targets = []
        self.anchors = set()
        self.meta = {}
        self.math = 0
        self.feed(source)

    def handle_starttag(self, name, attrs):
        data = dict(attrs)
        if "id" in data:
            self.anchors.add(data["id"])
        if name == "meta":
            self.meta[data.get("name")] = data.get("content")
        if name == "math":
            self.math += 1
        for key in ("src", "href"):
            if data.get(key):
                self.targets.append(data[key])


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inspect(path):
    page = Page(read(path))
    for ref in page.targets:
        url = urlsplit(ref)
        if url.scheme or url.netloc:
            continue
        if not url.path:
            if url.fragment and not url.fragment.startswith("/"):
                require(unquote(url.fragment) in page.anchors, f"Missing anchor {ref} in {path}")
            continue
        target = path.parent / unquote(url.path)
        if target.is_dir():
            target /= "index.html"
        require(target.is_file(), f"Missing link {ref} in {path}")
    return page


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check-citations", action="store_true")
    args = ap.parse_args()
    base = base_url()
    items = catalogue()
    metadata(items, check=True)
    inspect(DOCS / "index.html")
    for path in (DOCS / "reproducibility").rglob("index.html"):
        inspect(path)
    with zipfile.ZipFile(DOCS / "sources.zip") as archive:
        names = set(archive.namelist())
        require(archive.testzip() is None, "Unreadable source archive")
        for name in names:
            require(archive.read(name) == (ROOT / name).read_bytes(), f"Stale package entry {name}")
    if args.check_citations:
        Citation(cffstr=read(ROOT / "CITATION.cff")).validate()
    for slug, item in items.items():
        site = DOCS / slug
        page = inspect(site / "index.html")
        author = item["author"]
        require(page.meta.get("author") == author and page.meta.get("citation_author") == "Doe, John", slug)
        require(page.meta.get("citation_title") == item["title"] and page.math > 0, slug)
        require(page.meta.get("citation_publication_date") == str(item["date"]), slug)
        expected = "./" if base=="./" else base+slug+"/"
        require(page.meta["citation_pdf_url"] == expected+"paper.pdf", f"PDF address: {slug}")
        source = read(site / "index.html")
        obj = json.loads(source.split('<script type="application/ld+json">', 1)[1].split("</script>", 1)[0])
        require(obj["url"]==expected and page.meta["citation_abstract_html_url"]==expected,
                f"Article address: {slug}")
        require(obj["author"]["name"] == author and obj["license"] == LICENSE, slug)
        require(obj["encoding"]["contentUrl"] == page.meta["citation_pdf_url"], slug)
        pdf = PdfReader(site / "paper.pdf")
        require(pdf.metadata.author == author and len(pdf.pages) > 1, f"PDF metadata: {slug}")
        require(author in pdf.pages[0].extract_text(), f"PDF title page: {slug}")
        require((site/"paper.pdf").read_bytes()==(item["source"].parent/"main.pdf").read_bytes(),slug)
        md = read(site / "paper.md")
        require(author in md and "## Abstract" in md and "CC0 1.0 Universal" in md, slug)
        # Check locators across all editions, including line breaks in PDF text.
        def normalized(value):
            return re.sub(r"[^a-z0-9]", "", unicodedata.normalize("NFKC",value).lower())
        locators = [normalized(detail) for _,detail in LOCATOR.findall(read(item["source"]))]
        editions = {"HTML":source, "Markdown":md, "PDF":" ".join(re.sub(r'\n\s*'+str(i)+r'\s*\Z', '', p.extract_text()) for i,p in enumerate(pdf.pages, 1))}
        for edition,content in editions.items():
            flat=normalized(content)
            for detail in locators:
                require(detail in flat, f"{slug}: lost {edition} locator {detail}")
        for edition in (source, md):
            require("https://../" not in edition, f"Malformed related-paper URL: {slug}")
        for linkfile in (site/"index.html", site/"paper.md", site/"paper/html-head.html",
                         site/"paper/collection.bib", DOCS/"index.html", DOCS/"sitemap.xml"):
            require(not re.search(r"https?://(?:localhost|127\.0\.0\.1|\[::1\])",read(linkfile),re.I),
                    f"Loopback link in {linkfile}")
        require(read(site/"paper"/"manuscript.qmd")==read(item["source"]),slug)
        require(item["source"].relative_to(ROOT).as_posix() in names, slug)
        if args.check_citations:
            Citation(cffstr=read(site / "CITATION.cff")).validate()
        print(f"{slug}: {len(pdf.pages)} PDF pages, {page.math} MathML expressions")
    print(f"Publication files checked for {len(items)} articles.")


if __name__ == "__main__":
    main()
