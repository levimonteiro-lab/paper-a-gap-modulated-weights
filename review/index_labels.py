"""Build a source/page index from the labels resolved by TeX, with a list of unnumbered displays."""
import csv
import re
from pathlib import Path

def fields(line):
    result=[];level=0;start=0
    for i,c in enumerate(line):
        if i and line[i-1]=="\\":continue
        if c=="{":
            if level==0:start=i+1
            level+=1
        elif c=="}":
            level-=1
            if level==0:result.append(line[start:i])
    return result

def source_blocks(directory, name):
    main = directory / (name + ".tex")
    yield main, main.read_text(encoding="utf-8-sig").splitlines()
    for match in re.finditer(r"\\input\{(toy_[^}]+)\}", main.read_text(encoding="utf-8-sig")):
        child = (directory / match.group(1)).with_suffix(".tex")
        yield child, child.read_text(encoding="utf-8-sig").splitlines()

def write(root,work,volumes):
    with (root/"review"/"CLAIMS.tsv").open("w",newline="",encoding="utf8") as f:
        out=csv.writer(f,delimiter="\t")
        out.writerow(["volume","source_file","source_line","PDF_page_label","environment_or_target","printed_number","label","caption_or_opening"])
        for name in volumes:
            aux=(work/(name+".aux")).read_text(encoding="utf8")
            blocks=list(source_blocks(work, name))
            loc={}
            for source, lines in blocks:
                for i,s in enumerate(lines,1):
                    if s.lstrip().startswith("%"): continue
                    for m in re.finditer(r"\\label\{([^}]+)\}",s):
                        loc.setdefault(m.group(1),(source.name,i))
            for s in aux.splitlines():
                if not s.startswith(r"\newlabel{"):continue
                cols=fields(s)
                if len(cols)!=2 or cols[0] not in loc:continue
                inner=fields(cols[1])
                if len(inner)<4:continue
                out.writerow([name,*loc[cols[0]],inner[1],inner[3],inner[0],cols[0],inner[2][:240]])
            for source,lines in blocks:
                for i,s in enumerate(lines):
                    if s.lstrip().startswith("%"): continue
                    for m in re.finditer(r"\\\[|\\begin\{(?:align|equation|gather|multline|displaymath)\*?\}",s):
                        out.writerow([name,source.name,i+1,"","display source","",""," ".join(q.strip() for q in lines[i:i+3])[:240]])
