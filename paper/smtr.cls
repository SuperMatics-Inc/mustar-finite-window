\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{smtr}[2026/11/17 SuperMatics Technical Reports]
\DeclareOption*{\PassOptionsToClass{\CurrentOption}{article}}
\ProcessOptions\relax
\LoadClass[11pt,letterpaper]{article}

\RequirePackage[T1]{fontenc}
\RequirePackage{lmodern}
\RequirePackage[letterpaper,margin=1.1in,headheight=15pt,headsep=18pt]{geometry}
\RequirePackage{microtype}
\RequirePackage{amsmath,amssymb,amsthm}
\RequirePackage{graphicx,booktabs,tabularx}
\RequirePackage{xcolor}
\RequirePackage{titlesec,fancyhdr}
\RequirePackage{float}
\RequirePackage{hyperref}
\definecolor{smtrblue}{HTML}{1F3B73}
\hypersetup{colorlinks=true,linkcolor=smtrblue,citecolor=smtrblue,
  urlcolor=smtrblue,bookmarksnumbered=true,bookmarksdepth=2,
  pdfdisplaydoctitle=true}
\urlstyle{same}

\newcommand{\smtrnumber}[1]{\gdef\smtr@number{#1}}
\newcommand{\smtrshorttitle}[1]{\gdef\smtr@shorttitle{#1}}
\newcommand{\smtrdate}[1]{\gdef\smtr@date{#1}}
\newcommand{\smtraffiliation}[1]{\gdef\smtr@affiliation{#1}}
\newcommand{\smtremail}[1]{\gdef\smtr@email{#1}}
\newcommand{\smtrorcid}[1]{\gdef\smtr@orcid{#1}}
\newcommand{\smtrabstract}[1]{\long\gdef\smtr@abstract{#1}}
\newcommand{\smtrkeywords}[1]{\gdef\smtr@keywords{#1}}
\newcommand{\smtrmsc}[1]{\gdef\smtr@msc{#1}}
\newcommand{\smtrrepository}[1]{\gdef\smtr@repository{#1}}
\def\smtr@number{}
\def\smtr@shorttitle{}
\def\smtr@date{November 2026}
\def\smtr@affiliation{SuperMatics Inc., Berkeley, California, USA}
\def\smtr@email{}
\def\smtr@orcid{}
\def\smtr@abstract{}
\def\smtr@keywords{}
\def\smtr@msc{}
\def\smtr@repository{}

\titleformat{\section}{\large\sffamily\bfseries}{\thesection}{0.75em}{}
\titleformat{\subsection}{\normalsize\sffamily\bfseries}{\thesubsection}{0.75em}{}
\titleformat{\subsubsection}{\normalsize\sffamily\bfseries}{\thesubsubsection}{0.75em}{}
\titlespacing*{\section}{0pt}{2.2ex plus 0.6ex minus 0.2ex}{1.1ex plus 0.2ex}
\titlespacing*{\subsection}{0pt}{1.8ex plus 0.5ex minus 0.2ex}{0.8ex plus 0.2ex}
\titlespacing*{\subsubsection}{0pt}{1.6ex plus 0.4ex minus 0.2ex}{0.6ex plus 0.2ex}
\setlength{\parindent}{1.2em}
\setlength{\parskip}{0pt}
\setlength{\emergencystretch}{1em}
\raggedbottom
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\sffamily\nouppercase{\smtr@shorttitle}}
\fancyhead[R]{\footnotesize\sffamily\smtr@number}
\fancyfoot[C]{\small\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\renewcommand{\footrulewidth}{0pt}

\AtBeginDocument{%
  \hypersetup{pdftitle={\@title},pdfauthor={\@author},
    pdfsubject={SuperMatics Technical Report \smtr@number}}%
}
\renewcommand{\maketitle}{%
  \thispagestyle{empty}%
  \begingroup
  \setlength{\parindent}{0pt}%
  {\small\sffamily\color{smtrblue}SuperMatics Technical Report
    \smtr@number\enspace\textperiodcentered\enspace\smtr@date\par}%
  \vspace{0.7em}\hrule height 0.6pt\relax
  \vspace{2.0em}%
  {\fontsize{23}{28}\selectfont\bfseries\raggedright\@title\par}%
  \vspace{1.3em}%
  {\large\@author\par}%
  \vspace{0.35em}%
  {\small\smtr@affiliation\par}%
  {\small\href{mailto:\smtr@email}{\smtr@email}\par}%
  \ifx\smtr@orcid\@empty\else
    {\small ORCID: \href{https://orcid.org/\smtr@orcid}{\smtr@orcid}\par}%
  \fi
  \vspace{1.8em}%
  {\small\sffamily\bfseries Abstract\par}%
  \vspace{0.45em}%
  {\small\smtr@abstract\par}%
  \vspace{1.5em}%
  \hrule height 0.3pt\relax
  \vspace{0.65em}%
  {\small\renewcommand{\arraystretch}{1.22}%
  \begin{tabularx}{\linewidth}{@{}>{\sffamily\bfseries}p{1.12in}X@{}}
    Report DOI & \texttt{\smtrdoi}\\
    Supplement & Code, certificates and Lean: \texttt{\smtrsupp}\\
      & \expandafter\url\expandafter{\smtr@repository}\\
    Licence & \href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}\\
    Status & Technical report. Not peer reviewed.\\
    MSC 2020 & \smtr@msc\\
    Keywords & \smtr@keywords
  \end{tabularx}\par}%
  \vspace{0.65em}%
  \hrule height 0.3pt\relax
  \endgroup
  \clearpage
}
\endinput
