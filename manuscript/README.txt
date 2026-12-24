Detecting PPT entanglement at third order in the Deside–Kala–Cerf realignment hierarchy

Build the self-contained note with `tectonic note.tex` (Tectonic 0.17.0),
or run `pdflatex note.tex` twice. The bibliography is part of `note.tex`.
The note is licensed CC BY 4.0.

Theorem 1 determines which mixing weights work uniformly at a fixed
realignment trace norm over all equal finite local dimensions.
Proposition 3 gives a written proof for the two-qutrit family and minimality.
Run `python3 verify.py` to check the dimension-four state. The checker uses
exact integer and rational arithmetic on the 16-by-16 matrices. It checks
unit trace, the two Gram factorizations, the orthogonal basis of the
realignment row Gram matrix, and the values of (29), (D17) and (D18) for
the displayed state. The note gives a written proof of those calculations.

The Lean declaration [`DesidePPTThirdMoment.result`](https://github.com/the-omega-institute/trureturing/blob/117b6475edd4a52d361ce38a587d1fcf21365c57/D5/S3/Quantum/Entanglement/Witness/DesidePPTThirdMoment.lean#L277)
proves that (D17) does not hold for all PPT density matrices in positive,
equal finite local dimensions. The numerical comparisons with (29) and
(D18) apply to the same witness, not to the whole PPT class.
