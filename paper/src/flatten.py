"""Flatten the compiled multi-file source, inlining the generated bibliography."""
from pathlib import Path
import re
base=Path(__file__).resolve().parent
src=(base/'article.tex').read_text(encoding="utf-8")
src=re.sub(r"\\input\{([^}]+)\}",lambda a:(base/(a.group(1)+'.tex')).read_text(encoding="utf-8").rstrip(),src)
src=src.replace(r"""\bibliographystyle{plainnat}
\bibliography{refs}""",(base.parent/'build/article.bbl').read_text(encoding="utf-8").rstrip())
assert '\\input{' not in src and '\\bibliography{' not in src
(base.parent/'QMI-Local-Pauli.tex').write_text(src, encoding="utf-8")
