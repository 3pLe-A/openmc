"""Convert a '# %%' percent-format script into a Jupyter notebook.
usage: python py2nb.py script.py [out.ipynb] [workdir]"""
import sys, re
import nbformat
src = open(sys.argv[1]).read()
out = sys.argv[2] if len(sys.argv) > 2 else sys.argv[1].replace('.py', '.ipynb')
cells = []
for block in re.split(r'^# %%', src, flags=re.M):
    if not block.strip():
        continue
    if block.startswith(' [markdown]'):
        lines = block.split('\n')[1:]
        md = '\n'.join(l[2:] if l.startswith('# ') else l.lstrip('#') for l in lines).strip()
        cells.append(nbformat.v4.new_markdown_cell(md))
    else:
        cells.append(nbformat.v4.new_code_cell(block.split('\n', 1)[1].strip('\n')
                                               if '\n' in block else ''))
if len(sys.argv) > 3:
    workdir = sys.argv[3]
    note = ("**Where to run:** start Jupyter in `%s` (this notebook imports the "
            "helper modules and reads the inputs that live there), with the "
            "`openmc-td` kernel. Each stage writes its outputs next to it and is "
            "skipped when they already exist. In Jupyter the last cell "
            "(`if __name__ == '__main__'`) deliberately does nothing: call the "
            "stage functions (`stage_...()`, `run(...)`, `analyze()`) in new "
            "cells, in the order given above. From a shell: "
            "`python <script>.py <stage>` in the same folder." % workdir)
    cells.insert(1, nbformat.v4.new_markdown_cell(note))
nb = nbformat.v4.new_notebook(cells=cells)
nb.metadata['kernelspec'] = {'name': 'python3', 'display_name': 'Python 3 (openmc-td)',
                             'language': 'python'}
nbformat.write(nb, out)
print(out, len(cells), 'cells')
