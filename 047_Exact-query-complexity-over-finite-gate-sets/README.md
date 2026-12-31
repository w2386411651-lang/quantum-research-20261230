# Exact query complexity over finite gate sets

Author: RuoyuLiu

Read [the 11-page English manuscript](exactdj.pdf). The [offline explorer](alignment.html) is in Chinese. The upper bound in the manuscript uses subsets within each half. The general verification program also checks the full-set version. The 30-address program uses the two-half construction.

## Reproduction

Extract to a new folder. Run Python 3.11 or later with assertions enabled. For the full interaction check use Node.js 18 or later.

~~~text
python -B verify_exactdj.py --require-node
~~~

The runner verifies the SHA-256 manifest and starts five standard-library programs including a Node-based interaction test. Nothing needs to be uploaded. The tests check finite cases, identities, integer gates and the logic of the interactive page. They cannot certify historical priority or replace review of the proofs.

The [source](exactdj.tex) uses ordinary LaTeX packages under XeLaTeX. It optionally uses Times New Roman fonts named times.ttf, timesbd.ttf and timesi.ttf when present. Font files are not distributed. Pagination may differ with fallback fonts.

## Scope

The query bound requires exact decision on the promise, without abstention or unbounded retries. The language separation is relative to a constructed Boolean oracle. The polynomial degree concerns a one-sided representation on just the two prescribed layers.
