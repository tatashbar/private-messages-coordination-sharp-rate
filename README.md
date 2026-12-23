# How Many Private Messages Does Coordination Require? A Sharp Rate for Implementation in the Smallest Equilibrium

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25105024 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25105025 .

The results of this text and of a second one are brought together in [How many private messages does coordination require? Finite Signal Structures, Sharp Alphabet Bounds, and Decidability](https://github.com/tatashbar/how-many-private-messages-coordination), DOI 10.5281/zenodo.25579458.

## What this is

A paper (`paper/private_messages.pdf`, with its LaTeX source `paper/private_messages.tex`) and the programs that
check its constructions and its exact frontier, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: four Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer sends private, correlated messages to the players of a binary-action supermodular game and wants a
given joint law of states and actions to arise in the smallest equilibrium. Morris, Oyama and Takahashi (2024)
characterize the closure of the outcomes that can be implemented in this way, with type spaces of unbounded size,
and state as open the question of the smallest number of types. The paper asks the approximation form of that
question: how many messages per player are needed to come within total variation eps of a target?

## What is in the paper

1. Linear message bound (Theorem 1). In a fixed finite game with a dominance state of positive probability, every
   target in the closure can be approximated within eps with at most C/eps messages per player, where
   C = 2D^2(n-1)/(p m^2) + 2 depends on the game and the prior (D the largest gain, m the least gain in the
   dominance state, p its probability, n the number of players) but not on the target.
2. Exact frontier (Theorem 2). In a two-player, three-state game with a payoff parameter rho > 0, the least error
   with at most K messages per player is 1/2 for K = 1, 2 and 1/(2 Psi_{2K-2}(rho)) for K >= 3, an infimum that is
   not attained; Psi_T(rho) = 1 + (1+rho)(1 + rho + ... + rho^{T-3}). The lower bound holds for arbitrary
   correlated private signals and rests on an accounting of incentives across cuts in the order in which types
   adopt.
3. Three regimes (Corollary 1). For rho < 1 the error stays above (1-rho)/4; for rho = 1 it is 1/[2(4K-7)], so the
   rate 1/eps of Theorem 1 cannot be improved; for rho > 1 it falls geometrically.
4. With strict slack in sequential obedience, an alphabet of order log(1/eps) suffices (Proposition 1), and under a
   condition on the game this order is needed (Proposition 2).
5. At a fixed cap K the least error is a finite family of linear programs; for two players order K of them suffice.

## What is known and is used as such

The upper bound is a finite form of the construction of Morris, Oyama and Takahashi (2024). In their proof of
Theorem A.1(2) (Appendix A.1.2) each listed player observes a random offset plus its rank, omitted players
observe a low type, and a small mass in the dominance state sits on profiles with equal labels; in their proof of
Theorem 1 (Appendix A.2.1, footnote 32) the target is mixed with full revelation; and their Supplement B.2.4
already notes that a uniform offset gives a finite version for outcomes with strict slack. The tapered weights of
Proposition 1 truncate their geometric weights. The three-state game with rho = 2 and equal prior is their example
of Supplement B.2.7. What the paper adds is the cyclic wrap of the labels, the explicit alphabet size, the rate
1/eps with a constant uniform over the closure, and the matching lower bound with the exact frontier. Li, Song and
Zhao (2023) solve the problem with at most K signals exactly in a continuum-agent regime-change game, by an
accounting close in spirit to the cut argument here; their setting has a continuum of agents and a designer
objective, not finitely many players and the full law of states and actions.

## Limits

- Binary actions, supermodular and finite games, finitely many messages.
- The upper bound needs a dominance state of positive probability; its constant C depends on the game and the
  prior.
- The lower bound is proved for one family of two-player, three-state games, and it concerns reproducing the full
  law of states and actions, not optimizing a designer's objective.
- The frontier also bounds the worst of all equilibria only for K >= 3; for K = 1 a mixed equilibrium does worse,
  and K = 2 is left open.
- The exact linear programs cover alphabets of at most four messages; larger alphabets rest on the proof alone.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library and exact rational arithmetic (`lower_bound_lp.py`
also uses scipy, if it is installed, for an optional floating-point cross-check). Run every command from the
folder `code/`:

- `python3 check_constructions.py` (about 2 seconds): the path scheme of Theorem 2 in 100 instances, the example
  on unconditional action laws, and two cyclic and two tapered schemes.
- `python3 path_frontier.py` (about 6 seconds): the path scheme in 120 instances with uniqueness of the
  equilibrium, and the closed forms of the frontier.
- `python3 lower_bound_lp.py` (about 14 minutes): exact linear programs over all activation patterns for
  K = 2, 3, 4; the least error equals the formula in every case.
- `python3 cyclic_random.py 40` (about 6 minutes): the cyclic scheme of Theorem 1 on 40 random games, for three
  values of delta.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex private_messages.tex` three times in `paper/`. The reference list is written out
in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the main results and proofs were obtained with Astra 6.2; Claude Fable 5.2 was used for separate checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *How Many Private Messages Does Coordination Require? A Sharp Rate for Implementation in the Smallest Equilibrium.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25105024 (all versions); https://github.com/tatashbar/private-messages-coordination-sharp-rate.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
