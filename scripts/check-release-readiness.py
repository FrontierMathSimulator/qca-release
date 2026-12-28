"""Check the common license and article metadata before release."""
from publish import ROOT, catalogue, metadata, read

def main():
    items = catalogue()
    metadata(items, check=True)
    if "CC0 1.0 Universal" not in read(ROOT / "LICENSE"):
        raise SystemExit("Missing CC0 license")
    for m in items.values():
        if "**CC0 1.0 Universal**" not in read(m["source"]):
            raise SystemExit("Missing visible dedication in " + m["slug"])
    print(f"Publication metadata and licensing consistent across {len(items)} articles.")

if __name__ == "__main__":
    main()
