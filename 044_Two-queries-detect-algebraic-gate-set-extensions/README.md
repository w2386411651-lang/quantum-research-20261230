# Two queries detect algebraic gate-set extensions

[Manuscript](gateclasses.pdf) · [TeX source](gateclasses.tex) · [Offline examples in Chinese](rotation.html)

RuoyuLiu. Local draft dated 30 December 2026 UTC. No external submission or peer review.

## Reproduction

Extract the archive. From the extracted directory run the following with Python 3.11 or newer and Node.js 18 or newer.

~~~text
python -B verify_gateclasses.py --require-node
~~~

Python uses the standard library only. The entry point checks the SHA-256 manifest before running the five scripts. With no Node installation omit --require-node to skip the interaction test. Keep Python assertions enabled. The TeX source can use local Times fonts and falls back to default TeX fonts when those files are absent.

| Script | Scope |
|---|---|
| [General](verify_rotation_general.py) | Real inner products of complex entries, rephasing, first-column support and a phase example |
| [Stages](verify_rotation_stages.py) | Single rotation, polynomial and exact root tests |
| [Norm](verify_rotation_norm.py) | Joint denominators, certificates and proper subfamilies |
| [Two queries](verify_rotation_two.py) | Projection identities and forbidden-input ranks in the three 96-bit examples |
| [Interactive page](verify_rotation_html.py) | Exact reference probabilities and controls using a simulated document |

For an individual test of the rotation with squared cosine (5−2√3)/13 run this command.

~~~text
python -B verify_rotation_stages.py --poly 13 -10 1 --interval 0 1/4
~~~

The answer 2 is the least separating budget over rational affine tasks. It is not a count of rotation-gate calls. The scripts check finite instances. The universal statements rely on the manuscript proofs. No hardware runs are included.
