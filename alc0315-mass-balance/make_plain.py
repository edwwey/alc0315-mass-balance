"""Builds paper_plain.txt (copy-pastable text) from paper.tex: numbered citations, sections, figure/table captions."""
import re, subprocess, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
s = open(os.path.join(ROOT, "paper.tex")).read()
keys = re.findall(r'\\bibitem\{(\w+)\}', s); idx = {k: i + 1 for i, k in enumerate(keys)}
def fmt(ns):
    out = []; i = 0
    while i < len(ns):
        j = i
        while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1: j += 1
        if j == i: out.append(str(ns[i]))
        elif j == i + 1: out += [str(ns[i]), str(ns[j])]
        else: out.append(f"{ns[i]}-{ns[j]}")
        i = j + 1
    return "[" + ", ".join(out) + "]"
cite = lambda m: fmt(sorted(idx[k.strip()] for k in m.group(1).split(',')))
head = s[:s.index('\\begin{thebibliography}')]
refs = re.findall(r'\\bibitem\{\w+\}\s*(.*?)(?=\\bibitem|\\end\{thebibliography\}|\Z)', s[s.index('\\begin{thebibliography}'):], flags=re.S)
head = re.sub(r'\\cite\{([^}]*)\}', cite, head)
ab = re.search(r'\\begin\{abstract\}(.*?)\\end\{abstract\}', head, re.S).group(1)
head = head[:head.index('\\begin{abstract}')] + head[head.index('\\end{abstract}') + len('\\end{abstract}'):]
head = re.sub(r'\\maketitle', '', head)
head = re.sub(r'\\thanks\{[^}]*\}', '', head)
labels = {}; fi = ti = 0
for m in re.finditer(r'\\begin\{(figure|table)\}.*?\\label\{([^}]*)\}', head, re.S):
    if m.group(1) == 'figure': fi += 1; labels[m.group(2)] = fi
    else: ti += 1; labels[m.group(2)] = ti
head = re.sub(r'(Fig\.|Figure|Table)~\\ref\{([^}]*)\}', lambda m: f"{m.group(1)} {labels[m.group(2)]}", head)
head = re.sub(r'\\ref\{([^}]*)\}', lambda m: str(labels[m.group(1)]), head)
def figrep(m):
    kind = m.group(1); body = m.group(0)
    cap = re.search(r'\\caption\{(.*?)\}\\label\{([^}]*)\}', body, re.S); n = labels[cap.group(2)]
    if kind == "figure": return f"\n\n\\noindent\\textbf{{Figure {n}.}} {cap.group(1)} [figure]\n\n"
    tab = re.search(r'\\begin\{tabular\}.*?\\end\{tabular\}', body, re.S).group(0)
    return f"\n\n\\noindent\\textbf{{Table {n}.}} {cap.group(1)}\n\n{tab}\n\n"
head = re.sub(r'\\begin\{(figure|table)\}.*?\\end\{\1\}', figrep, head, flags=re.S)
sec = sub = 0
def secrep(m):
    global sec, sub
    if m.group(1) == 'section*': return m.group(0)
    if m.group(1) == 'section': sec += 1; sub = 0; return f"\\section{{{sec}. {m.group(2)}}}"
    sub += 1; return f"\\subsection{{{sec}.{sub} {m.group(2)}}}"
head = re.sub(r'\\(section\*?|subsection)\{([^}]*)\}', secrep, head)
open('/tmp/body.tex', 'w').write(head + "\n\\end{document}\n")
subprocess.run(['pandoc', '/tmp/body.tex', '-f', 'latex', '-t', 'plain', '--wrap=none', '-o', '/tmp/body.txt'], check=True)
def conv(x):
    open('/tmp/x.tex', 'w').write(x.strip())
    return subprocess.run(['pandoc', '/tmp/x.tex', '-f', 'latex', '-t', 'plain', '--wrap=none'], capture_output=True, text=True).stdout.strip()
title = re.search(r'\\title\{\\textbf\{(.*?)\}\}', s, re.S).group(1)
body = open('/tmp/body.txt').read().strip()
body = re.sub(r'\n\[1\] Corresponding author[^\n]*\n', '\n', body)
txt = title + "\n\nEdward Ong-Mellor (Department of Chemical Engineering, Imperial College London; edward.ong-mellor25@ic.ac.uk); co-authors to be confirmed\n\nAbstract\n\n" + conv(re.sub(r'\\cite\{([^}]*)\}', cite, ab)) + "\n\n" + body + "\n\nReferences\n\n"
txt += "\n".join(f"[{i}] {conv(r)}" for i, r in enumerate(refs, 1)) + "\n"
txt = txt.replace(" ,", ",").replace(" .", ".").replace("^(∘)C", "°C").replace("(∘)", "°").replace("\u2009", " ")
open(os.path.join(ROOT, "paper_plain.txt"), "w").write(txt); print(len(txt.split()), "words")
