# Exact stabilization thresholds for cubic harmonic blocks

[Read the paper](paper.md) · [Inspect the checker](verify_cubic_stabilization.py) · [See the verification log](verification.txt)

For a polynomial $g$, take all the integers from $g(n-1)+1$ through $g(n)$ and round their harmonic mean down. The paper asks **when the eventual floor formula first holds without any further exceptions**.

For $g(n)=4n^3+K$ and every nonnegative integer $K$, the answer is exact:

$$
m_n=4n^3-6n^2+3n+K-1 \quad\Longleftrightarrow\quad n\ge 15K+9.
$$

For example, when $K=1$ the formula gives 45,563 at $n=23$ but the actual floor is 45,564. At $n=24$ both are 51,912, and they agree thereafter.

## Exact thresholds

| Block endpoint | First permanent index |
|:---|:---|
| $4n^3+K$ | $15K+9$ |
| $12n^3+K$ | $5K+4$ |
| $20n^3+K$ | $3K+3$ |
| $60n^3+K$ | $K+2$ |
| $4n^3-2n+K$ | $\lfloor(15K+13)/11\rfloor+1$ |

In all five cases every earlier floor exceeds its eventual formula. The four-lag recurrence, indexed by its newest term, starts four indices later. The paper also gives a counterexample to extending the same rounding rule to all odd multipliers.

For an arbitrary fixed integral cubic shape with positive leading coefficient, the paper derives two possible growth rates under vertical translation: linear in $K$ or proportional to $\sqrt K$, up to bounded additive error.

## Reproduce the calculations

Use Python 3.10 or later with SymPy. The reference run used Python 3.14.8 and SymPy 1.14.0. From the repository root in a fresh virtual environment:

```sh
python -m pip install -r requirements.txt
python verify_cubic_stabilization.py
```

Compare the output with [verification.txt](verification.txt). The checker tests polynomial identities, signs, 477 direct block sums and 100 further enclosures through $K=10^{12}$. Six additional local windows illustrate the asymptotic results. The script does not prove the analytic inequalities or replace independent review.

## Research process

Steve Altes and Remy Altes directed the investigation and requested the sharp-threshold analysis, generalizations, and adversarial review. Perplexity Computer formulated the threshold conjectures, developed the mathematical arguments, wrote the manuscript and checker, and performed the initial self-review. The self-review was not independent.

This working paper is open for scrutiny. Neither peer review, formal verification nor priority is claimed. For earlier results on [OEIS A227012](https://oeis.org/A227012), general recurrence proofs and exact finite transitions, see [the discussion of prior work](paper.md#relation-to-existing-work).

To flag a problem, open an issue with the theorem, equation, or reproducible example. References to earlier work on thresholds as functions of the translation parameter are especially welcome.
