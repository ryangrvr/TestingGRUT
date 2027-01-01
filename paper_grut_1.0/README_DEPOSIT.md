# GRUT 1.0.1

**Grand Responsive Universe Theory.** D. Ryan Grover, 1 January 2027. CC BY 4.0.

| File | What it is |
|---|---|
| **GRUT_1.0.1_paper.pdf** | The technical paper: assumptions, derivations, predictions, limits |
| **GRUT_1.0.1_textbook.pdf** | The whole story in plain language |
| theory/ | The theory page, the predictions, and every program that the chain rests on |
| independent_checks/ | The same results a second time, from separate code |
| paper_source/ | LaTeX source and figures |
| FINGERPRINTS.json | SHA-256 of every file |

## Check it

```
pip install -r theory/requirements.txt      # and a C compiler (gcc)
cd theory/code && python whole.py           # 30 links of the chain, about half a minute
cd ../../independent_checks && python algebra.py && python squares.py && python reduction.py && python exact_burst.py
```

## What it is, and what it is not

- A working theory on known laws. **Not** a complete theory of everything
- **Nothing specific to GRUT has been confirmed by measurement**
- It can fail: kinds of neutrinos 3.07 to 3.13, and the ripples tied to the tilt. It requires constant dark energy, which recent surveys disfavor at 2.7 to 3.5 sigma, and closed space, against which they lean by about 2 sigma
- **With its present content it leaves no matter over, so a piece is missing.** Three families and 35 numbers are put in
- No external peer review. AI systems calculated, programmed, drafted and reviewed under the author's direction
