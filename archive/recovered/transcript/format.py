import json,re,datetime,pathlib
msgs=json.load(open('public.json'))
assert len(msgs)==137
out=[r"""\documentclass[10pt,a4paper]{article}
\usepackage[left=54bp,right=54bp,top=49bp,bottom=52bp,footskip=29bp]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{tgheros,tgcursor,amsmath,amssymb,xcolor,fancyhdr,lastpage,needspace}
\renewcommand{\familydefault}{\sfdefault}
\input{glyphtounicode}\pdfgentounicode=1
\pdfglyphtounicode{parenleftbig}{0028}
\pdfglyphtounicode{parenleftBig}{0028}
\pdfglyphtounicode{parenleftbigg}{0028}
\pdfglyphtounicode{parenleftBigg}{0028}
\pdfglyphtounicode{parenrightbig}{0029}
\pdfglyphtounicode{parenrightBig}{0029}
\pdfglyphtounicode{parenrightbigg}{0029}
\pdfglyphtounicode{parenrightBigg}{0029}
\pdfglyphtounicode{summationdisplay}{2211}
\pdfglyphtounicode{mapsto}{007C}
\definecolor{ink}{HTML}{20252A}
\definecolor{slate}{HTML}{505A64}
\definecolor{heading}{HTML}{274B65}
\definecolor{line}{HTML}{D9E1E7}
\definecolor{urlblue}{HTML}{205A82}
\PassOptionsToPackage{hyphens}{url}
\usepackage[unicode,colorlinks,linkcolor=heading,urlcolor=urlblue,bookmarksopen=true,pdftitle={Research conversation transcript — Toroidal N-queens},pdfauthor={User and OpenAI Codex},pdfsubject={29–30 December 2026}]{hyperref}
\urlstyle{same}
\pagestyle{fancy}\fancyhf{}
\renewcommand{\headrulewidth}{0pt}
\renewcommand{\footrule}{\hbox to\headwidth{\color{line}\leaders\hrule height .45bp\hfill}\vskip5bp}
\fancyfoot[L]{\fontsize{8bp}{10bp}\selectfont\color{slate}Research conversation \textbar{} 29–30 December 2026}
\fancyfoot[R]{\fontsize{8bp}{10bp}\selectfont\color{slate}\thepage{} / \pageref*{LastPage}}
\setlength{\parindent}{0pt}\setlength{\parskip}{0pt}
\setlength{\emergencystretch}{3em}
\hyphenpenalty=10000\exhyphenpenalty=10000
\widowpenalty=10000\clubpenalty=10000
\raggedbottom\raggedright
\newcommand\entry[4]{\par{\fontsize{9bp}{12bp}\selectfont\color{heading}\bfseries #1\quad #2\enspace /\enspace #3\enspace /\enspace #4\par}\nobreak\vspace{5bp}\nobreak}
\newcommand\bodytype{\fontsize{10.2bp}{14.4bp}\selectfont\color{ink}\abovedisplayskip=6bp\belowdisplayskip=6bp\abovedisplayshortskip=5bp\belowdisplayshortskip=5bp}
\begin{document}\bodytype
{\fontsize{22bp}{26bp}\selectfont\bfseries Research conversation transcript\par}
\vspace{4bp}
{\fontsize{12bp}{16bp}\selectfont Sharp asymptotic enumeration of toroidal N-queens configurations\\29–30 December 2026\par}
\vspace{10bp}
{\fontsize{9bp}{12.5bp}\selectfont\color{slate}This transcript contains 137 chronological entries from the saved conversation. It includes 14 user messages, 120 assistant progress updates and three final replies. It begins with the research prompt and ends with the request for this transcript. All times are UTC. The wording is preserved, with equations and links formatted for print. Earlier updates describe work in progress. Linked files remain in the repository. Tool activity, private reasoning and automatically supplied context are omitted.\par}
\vspace{13bp}
"""]
def plain(s):
 table={'#':r'\#','%':r'\%','&':r'\&','_':r'\_','^':r'\textasciicircum{}','{':r'\{','}':r'\}','→':r'\(\to\)','−':r'\ensuremath{-}'}
 return ''.join(table.get(c,c) for c in s)
inline=re.compile(r'\\\(.*?\\\)|\\\[.*?\\\]|\[([^\]]+?)\]\((https://[^\s\)]+)\)|(https://[^\s]+)|\*\*(.+?)\*\*|¤([^¤]+)¤',re.S)
def fmt(s):
 s=s.replace('\x60','¤')
 p=0;buf=[]
 for x in inline.finditer(s):
  buf.append(plain(s[p:x.start()]))
  if x[1]: buf.append(r'\href{'+x[2]+'}{'+plain(x[1])+'}')
  elif x[3]:buf.append(r'\url{'+x[3]+'}')
  elif x[4]:buf.append(r'\textbf{'+plain(x[4])+'}')
  elif x[5]:buf.append(r'\texttt{'+plain(x[5])+'}')
  else:
   f=x[0]
   assert set(re.findall(r'\\([A-Za-z]+)',f)) <= set("big gcd mid nmid floor lfloor rfloor le ge exp mathbf times epsilon varepsilon boxed left right frac mapsto".split()),f
   buf.append(f)
  p=x.end()
 buf.append(plain(s[p:]))
 return ''.join(buf)
def para(s,i):
 if i==1:
  if s.startswith("Let T(N)"):return r"Let \(T(N)\) denote the number of permutations \(f\) of \(\mathbb Z/N\mathbb Z\) such that \(f(x)+x\) and \(f(x)-x\) are also permutations."
  if s.startswith("Pólya "):return r"Pólya established that \(T(N)>0\) if and only if \(\gcd(N,6)=1\). Bowtell and Keevash proved that, along these admissible integers,"
  if s.startswith("T(N) ="):return r'\hspace*{15bp}\(\displaystyle T(N)=\big((1+o(1))N/e^3\big)^N.\)'
  if s.startswith("Let G="):return r'Let \(G=\mathbb Z/N\mathbb Z\) and let \(S\subset G^N\) be the set of permutation vectors. Consider the equivalent symmetric formulation'
  if s.startswith("N! T(N)"):return r'\hspace*{15bp}\(\displaystyle N!\,T(N)=\sum_{a,b\in G^N} 1_S(a)1_S(b)1_S(a+b)1_S(a-b).\)'
  if s.startswith("Another principal"):return fmt(s.split("system a,b")[0])+r'system \(a,b,a+b,a-b\).'
 if s.startswith('- '):return '\n'.join(r'{\hangindent=13bp\noindent\makebox[13bp][l]{\textbullet}'+fmt(line[2:])+r'\par}' for line in s.splitlines())
 return fmt(s)
marks={1:'Research prompt',2:'Initial work and proof development',93:'Progress and scope',113:'Final verification and publication',121:'Research archive',127:'Contribution report and original prompt',137:'Transcript request'}
for i,m in enumerate(msgs,1):
 stamp=datetime.datetime.fromisoformat(m['stamp'].replace('Z','+00:00')).strftime('%d %b %Y, %H:%M:%S UTC')
 label={None:'Message','commentary':'Progress update','final_answer':'Final answer'}[m['phase']]
 if i>1:out.append(r'\par\addvspace{13bp}\noindent\begin{minipage}[t]{\linewidth}\raggedright\bodytype')
 if i in marks:out.append(r'\pdfbookmark[0]{'+marks[i]+'}{message'+str(i)+'}')
 out.append(r'\entry{%02d}{%s}{%s}{%s}'%(i,m['who'].title(),label,stamp))
 for j,para_text in enumerate(m['msg'].strip().split('\n\n')):
  if j:out.append(r'\par\vspace{5bp}')
  out.append(para(para_text,i)+r'\par')
 if i>1:out.append(r'\end{minipage}\par')
out.append(r'\end{document}')
pathlib.Path('log.tex').write_text('\n'.join(out))
