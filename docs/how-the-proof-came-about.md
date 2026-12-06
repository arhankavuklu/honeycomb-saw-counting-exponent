# How this proof came about

*Arhan Kavuklu*

## How it started

I was reading about the exponent of matrix multiplication on OpenAI’s mathematics GitHub page when a different title caught my eye, *Mass and covering exponents for fixed-length honeycomb walks*. That preprint gives a diameter exponent of $3/4$. Pick a self-avoiding walk uniformly from all the $n$-step walks starting at one honeycomb vertex. The preprint says that its diameter is typically between $n^{3/4-\varepsilon}$ and $n^{3/4+\varepsilon}$ for any fixed $\varepsilon>0$ and large $n$. Then I saw the other papers OpenAI had released around it. Reading their titles, I had the sudden feeling that the counting exponent might fall too. [OpenAI’s mathematics repository](https://github.com/openai/math) · [The fixed-length preprint, version used here](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Mass-and-covering-exponents-for-fixed-length-honeycomb-walks-September-26-2026/main.pdf)

I already knew a little about self-avoiding walks from reading about the Fields medalist Hugo Duminil-Copin. He and Stanislav Smirnov proved that the number $c_n$ of $n$-step honeycomb walks from one vertex has exponential growth rate $\lim_{n\to\infty}c_n^{1/n}=\mu$, where $\mu=\sqrt{2+\sqrt{2}}$. What is left when you divide $c_n$ by $\mu^n$? Bernard Nienhuis’s 1982 prediction gives a power $11/32$ for that remaining factor, or $\gamma=43/32$ in the usual notation. That was the question I wanted to pursue. [Duminil-Copin and Smirnov](https://doi.org/10.4007/annals.2012.175.3.14) · [Nienhuis](https://doi.org/10.1103/PhysRevLett.49.1062)

Before starting, I asked several AI models, including Claude and Gemini 4 Neon, whether the counting exponent followed directly from the preprints. Their assessment was that the papers gave us a place to start and left us a real mathematical problem. That made me want to try. The honeycomb lattice seemed like the right place. The existing estimates concern this precise lattice, and on a cylinder its transfer matrix has enough structure to calculate quantities exactly.

## How the work was done

I credit GPT-6.2 Astra with the mathematical ideas and the proofs developed in this paper, including the step with the tagged sites below. I chose the problem and directed the work over several days. I decided which directions to set aside, which gaps to return to and which intermediate claims could be turned into checks that another person could run.

From my side, it was one sustained back-and-forth with Astra. The model would propose an argument. I would read its explanation, pick out a step that still seemed to need work, and ask it to try again. I found the progress updates especially helpful when they identified exactly what an estimate gave us and what was still missing. I also asked Claude Opus 5.5 and Gemini 4 Neon how they judged our progress. Astra’s proposals struck me as the most promising for this particular problem. A conversation with Claude helped persuade me to look beyond the approaches we had been discussing and bring in tools from another part of mathematics. AI agents also helped review proof steps, write numerical checks and prepare the figures in this repository.

My estimate from my account’s usage meter is that the project used about one and a half weekly allowances on my $100 ChatGPT Pro plan. OpenAI’s work on Navier–Stokes was the large-scale effort I had in mind for comparison. I only have a usage estimate for my own project.

## Where we got stuck

Imagine wrapping the honeycomb lattice around a cylinder with $N$ sites on its rim. On that rim the transfer matrix gives us a current, $A_N$, that sums over all possible starting sites with complex phases attached. Using the preprint machinery, the paper obtains $A_N=N^{31/48+o(1)}$. Counting walks needs a positive weight for walks starting at **one prescribed midpoint**. Contributions of different phases can cancel in the sum. Even its exact size does not tell us the size of that local weight.

One attempt makes the obstruction quite concrete. We wanted a Cauchy–Schwarz bound after gluing two open configurations. For two particular configurations on three occupied ports, gluing either one to itself has weight zero, while gluing one to the other has weight one. The resulting pairing has matrix $\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ and a negative eigenvalue. The ordinary Cauchy–Schwarz inequality needs a positive pairing. We could write down a spatial estimate strong enough to finish this step, but it had become an assumption. An early set of notes called the paragraph “The spatial localization estimate still needed.” The sentence that stated the missing bound ended with “is not proved here.”

## The breakthrough

I remember my joy and surprise when I read Astra’s proposal. The quantity we could calculate and the one we needed could be read from the same family of functions. It seemed to me a genuinely original way of using familiar tools.

Give an extra site on the rim, a *tag*, a free complex parameter $z$. The paper identifies its amplitude $J(z)$ with a constant multiple of Baxter’s trigonometric polynomial $Q(z)$. The Bethe roots fix the shape of this polynomial. As $z$ goes up the imaginary axis, its leading coefficient gives the summed current and determines the size of the missing constant. That accounts for the global measurement.

![Phase and constant-modulus curves of the tagged amplitude at width 13, beside cylinder diagrams showing the summed rim current and the two possible first steps from one midpoint.](../paper/figures/tagged-source.png)

*At circumference 13, the white dots show the zeros fixed by the Bethe roots. The arrow indicates the global reading. The diamonds are the real parameter shifts used in the calculation. [Vector figure](../paper/figures/tagged-source.pdf)*

To get the local measurement, introduce a second tag and set the two parameters to $(z,w)=(-3\pi/8,0)$. At these values the tags fuse with a prescribed site. The resulting formula uses shifted values of the same $Q$. A walk at the chosen midpoint can begin along either half of its edge. Their contributions carry a common phase, so removing that phase gives the sum of their positive weights. Now the comparison works in both directions. The sparsely spaced roots at the two ends of the root list give the factor $N^{-3/8+o(1)}$ in the local-to-global ratio. Section 6 of the paper gives the two-tag argument. [Paper](../paper/honeycomb-counting-exponent.pdf)

What I find beautiful is that a parameter introduced to solve a lattice model ends up answering a question about where a walk starts. With the local source in hand, the argument removes a terminal bridge and estimates the mass of the remaining end in the plane, obtaining the power $25/64$. Joining two such ends to a bridge of prescribed length gives the lower counting power $2(25/64)-7/16=11/32$. A separate upper bound using up to four bridges is essential for the claim about *all* walks. Summation over length then gives $43/32$. [Proof roadmap](../paper/figures/proof-roadmap.pdf)

## What I can and cannot vouch for

My background is in deep learning and computer science. I am not an expert in probability or mathematical physics, and I cannot personally certify every step of this argument. The finite checks give me confidence in specific places. At width 13, for instance, the tagged formula and the direct transfer matrix give the same local-to-global ratio, $0.41023709$ to the precision shown. A reader can reproduce that calculation with `python -m checks tagged-polynomial`. The repository also includes exact counts on small graphs. [Checks and expected output](../README.md)

The large-width and large-length estimates need a different kind of scrutiny. I would particularly welcome an expert reading of the probabilistic arguments in Section 7. The proposed proof also depends on results from four OpenAI preprints. Appendix A identifies precisely which statements are imported. My assessment of the counting exponent is conditional on those inputs, and I would welcome independent review of them as well. I am sharing the paper now because I think a serious candidate can be useful while that checking is under way. The tagged-source construction may have uses beyond this problem. [Pinned preprints](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints)

## Questions that remain

The argument concerns walks on the honeycomb lattice. Its cylinder calculation uses that lattice’s exact solvability. Finding a replacement on the square lattice is one question. Another is whether the rescaled walk converges to Schramm–Loewner evolution with $\kappa=8/3$, as conjectured by Lawler, Schramm and Werner. The counting exponent alone leaves that question open. [Lawler, Schramm and Werner](https://arxiv.org/abs/math/0204277)

I suspect both questions will see progress. The scaling-limit identification seems harder to me and may need another breakthrough. I would be curious to see what today’s models could do with it, though I haven’t tried that as a separate project.

## Thanks

I’m grateful to OpenAI for releasing the preprints that prompted this work, and to the mathematicians and physicists whose ideas made the question accessible to me, from Nienhuis’s prediction to Duminil-Copin and Smirnov’s computation of the connective constant. Finally, my thanks to the people at OpenAI, Anthropic and Google DeepMind who train and run the models I worked with.
