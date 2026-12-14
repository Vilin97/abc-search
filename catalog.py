"""Extract and validate triples from the downloaded NumberDB catalogue."""
from collections import defaultdict
from html.parser import HTMLParser
from math import gcd
from pathlib import Path

class Catalogue(HTMLParser):
    def __init__(self):
        super().__init__()
        self.triples=defaultdict(dict)
        self.record=None
        self.reading=False

    def handle_starttag(self,tag,attrs):
        if tag!="div":
            return
        attrs=dict(attrs)
        classes=attrs.get("class","").split()
        if "table-block" in classes and "," in attrs.get("id",""):
            score,side=attrs["id"].rsplit(",",1)
            self.record=score,side
        if self.record and "table-number" in classes:
            self.reading=True

    def handle_endtag(self,tag):
        if tag=="div" and self.reading:
            self.reading=False
            self.record=None

    def handle_data(self,data):
        n=data.strip()
        if self.reading and n.isdigit():
            score,side=self.record
            self.triples[score][side]=int(n)

def main():
    parser=Catalogue()
    parser.feed(Path("sources/highquality.html").read_text())
    count=0
    for record in parser.triples.values():
        if record.keys()>={"a","b","c"}:
            a,b,c=map(record.get,"abc")
            if a+b==c and gcd(a,b)==1:
                print(a,b,c)
                count+=1
    if count<200:
        raise RuntimeError(f"catalogue truncated, parsed {count} rows")

if __name__=="__main__":
    main()
