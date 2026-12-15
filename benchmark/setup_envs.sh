#!/usr/bin/env bash
# Create one isolated environment per comparison tool (pinned versions) with uv.
# Usage: BENCH_ENVS=$HOME/bench-envs bash benchmark/setup_envs.sh
set -euo pipefail
E=${BENCH_ENVS:-$HOME/bench-envs}
OLIVAR_COMMIT=b632a2f59d883b56eabc1d14c412f9b73f8ba2cb
mkdir -p "$E"
cd "$E"
command -v uv >/dev/null || pip install uv
uv python install 3.12 3.8

# PrimalScheme v1 pins primer3-py 0.6.1, which needs Python 3.8 and Cython < 3 to build.
uv venv -p 3.8 ps1
echo 'cython<3' > ps1-build-constraints.txt
uv pip install -p ps1/bin/python --build-constraint ps1-build-constraints.txt primalscheme==1.4.1

uv venv -p 3.12 ps3
uv pip install -p ps3/bin/python primalscheme3==3.4.0

uv venv -p 3.12 varvamp
uv pip install -p varvamp/bin/python varvamp==1.3.2

# Olivar is distributed through Bioconda; its pip metadata declares no dependencies,
# so install them explicitly (README list; BLAST and MAFFT are only needed for a
# background database / unaligned input, which the benchmark does not use yet).
uv venv -p 3.12 olivar
uv pip install -p olivar/bin/python "olivar @ git+https://github.com/treangenlab/Olivar@$OLIVAR_COMMIT" \
    biopython "numpy<2" pandas "plotly>=5.13,<6" tqdm
rm -rf olivar-src
git clone -q https://github.com/treangenlab/Olivar olivar-src
git -C olivar-src checkout -q "$OLIVAR_COMMIT"
{ echo "#!$E/olivar/bin/python"; tail -n +2 olivar-src/olivar; } > olivar/bin/olivar
chmod +x olivar/bin/olivar

# Scoring environment (primer3-py for ntthal dimer energies).
uv venv -p 3.12 score
uv pip install -p score/bin/python primer3-py numpy

{
  printf 'tool\tversion\n'
  printf 'primalscheme\t%s\n' "$(ps1/bin/python -c 'import importlib.metadata as m; print(m.version("primalscheme"))')"
  printf 'primalscheme3\t%s\n' "$(ps3/bin/python -c 'import importlib.metadata as m; print(m.version("primalscheme3"))')"
  printf 'varvamp\t%s\n' "$(varvamp/bin/python -c 'import importlib.metadata as m; print(m.version("varvamp"))')"
  printf 'olivar\t%s (git %s)\n' "$(olivar/bin/python -c 'import importlib.metadata as m; print(m.version("olivar"))')" "$OLIVAR_COMMIT"
  printf 'primer3-py (scoring)\t%s\n' "$(score/bin/python -c 'import importlib.metadata as m; print(m.version("primer3-py"))')"
} > versions.tsv
cat versions.tsv
