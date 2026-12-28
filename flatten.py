"""Flatten the compiled multi-file source, inlining the generated bibliography."""
from pathlib import Path
import re
base=Path(__file__).resolve().parent
src=(base/'article.tex').read_text()
src=re.sub(r"\\input\{([^}]+)\}",lambda a:(base/(a.group(1)+'.tex')).read_text().rstrip(),src)
src=src.replace(r"""\bibliographystyle{plainnat}
\bibliography{refs}""",(base/'build/article.bbl').read_text().rstrip())
assert '\\input{' not in src and '\\bibliography{' not in src
(base/'QMI-Local-Pauli.tex').write_text(src)
