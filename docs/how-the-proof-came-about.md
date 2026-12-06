# How this proof came about

## How it started

I was on OpenAI's openai/math GitHub page, reading their proof about the exponent of matrix multiplication, when I noticed: [*Mass and covering exponents for fixed-length honeycomb walks*][mass-preprint]. It proves the other famous exponent of self-avoiding walks on the honeycomb lattice: a typical walk of length $n$ has diameter about $n^{3/4}$. Then I saw that OpenAI had released a whole group of related papers, with a lot of machinery built around it. I read their titles and suddenly I had the feeling that the counting exponent would fall too.

I already knew a little about self-avoiding walks from reading about the work of the Fields medalist Hugo Duminil-Copin. With Stanislav Smirnov he proved that the number of $n$-step walks on the honeycomb lattice grows like $\mu^n$, with $\mu = \sqrt{2 + \sqrt{2}}$. The natural next question is the correction to that growth. Physicists have predicted since Bernard Nienhuis's work in 1982 that $c_n \approx \mu^n \cdot n^{11/32}$, that is $\gamma = 43/32$, but nobody had proved it.

Before starting, I asked several AI models, including Claude and Gemini 4 Neon, whether the counting exponent would follow from OpenAI's preprints. They agreed that it would not follow directly: the preprints were a good starting point, but a proof would need new ideas and machinery that the papers did not contain. What they said convinced me the problem was worth attacking. So did the fact that the strongest concrete results were on the honeycomb lattice, where the model is exactly solvable and there is a lot of structure to work with.

## How the work was done

To be clear about credit: the mathematical ideas and proofs, including the breakthrough below, were found by GPT-6.2 Astra. My part was choosing the problem, steering the work over several days, deciding which directions to drop, and making sure the result could be checked: picking out which steps of the proof could be tested by computer, having those tests written as code that anyone can rerun.

I worked with GPT-6.2 Astra. I did not use swarms of agents or parallel exploration. It did not find the proof in one shot. The work was iterative: back-and-forth over several days, in which the model proposed something, I replied and steered, and it tried again. In total the project used about one and a half times my weekly usage limit on the 100-dollar ChatGPT Pro plan. Next to efforts like OpenAI's attack on Navier–Stokes, which ran many agents in parallel, the compute behind this proof was small.

Reading the model's visible chain of thought helped enormously. I could see where it was stuck and which directions were dead ends, and that made me much better at steering it. I chose Astra for the attack because its attempts were sharper and cleverer, and its intuition about the problem was better than that of Gemini 4 Neon or Claude Opus 5.5. But I used these models to understand where the work stood and discuss where each direction might lead. At one point, a discussion with Claude made it clear to me that the most popular way of attacking this problem will not turn out to be fruitful: we would need to borrow tools from other areas of mathematics, plus some genuinely clever idea that changed how we were thinking about the problem.

## Where we were stuck

The approach works on a cylinder of circumference $N$, where the honeycomb walk becomes an exactly solvable ("integrable") model. On the cylinder, one quantity can be computed exactly: the walk's starting weight summed over all $N$ sites of a row, with complex phase factors attached. This is the "magnetic current", and with the preprints' machinery we could show that it grows like $N^{31/48}$.

Counting walks needs something else: the weight of walks that start at one fixed point, as a positive quantity. The summed current is a global quantity, and its terms carry phases that can cancel each other, so on its own it gives only one-sided bounds. The standard tool for splitting a sum into its parts, the Cauchy–Schwarz inequality, provably fails here, because the natural pairing between the pieces is indefinite. For a while our notes had a paragraph titled "The spatial localization estimate still needed", ending with the words "is not proved here".

## The breakthrough

Then Astra found a way through. I cannot describe my joy and surprise when I first read the solution it found. It was clever, and as far as I can tell, original.

### The idea in brief

Put an extra site, a "tag", on the edge of the cylinder, and give it a free complex parameter $z$. In one line:

The tagged amplitude is a known polynomial, Baxter's $Q(z)$, so sliding $z$ from $i\infty$ (every site summed) to $-3\pi/8$ (one site) turns $\text{local} \div \text{global}$ into a product over the Bethe roots, $N^{-3/8}$, and two tags make both first steps positive, so the bound is two-sided.

What I find beautiful is how many fields it stitches together. The tag idea joins exactly solvable models, the asymptotics of Bethe roots and probability theory into one argument.

None of these tools is new on its own: spectral parameters, fusion and Baxter's polynomial are decades old. The new move was to use a spectral parameter as a continuous dial between "every site at once" and "one site", and to notice that two tags make the answer positive.

## What I can and cannot vouch for

I am not an expert in probability, mathematics or mathematical physics (my background is in deep learning and computer science). The mathematics in this paper is far beyond my own knowledge, and I cannot confirm on my own that every step is correct.

What gives me some confidence is the checking. This repository includes reproducible checks, numerical and exact. On finite systems, they test nearly every algebraic identity and combinatorial decomposition the proof uses. What they cannot test are the asymptotic estimates, especially the long probabilistic arguments in Section 7, which need expert reading.

The proof also depends on four of OpenAI's preprints being correct. As far as I know, they have not been independently reviewed either, and they need the same careful expert checking.

I'm sharing this now because I think a serious candidate is useful to the community even before it is fully verified, and because I think the machinery Astra stitched together is clever enough to help with other problems in the field.

## What this does not prove

It does not prove that self-avoiding walk converges to $\mathrm{SLE}(8/3)$, Schramm–Loewner evolution with $\kappa = 8/3$, as conjectured by Lawler, Schramm and Werner.

It does not cover other lattices, such as the square lattice. The argument relies on the exact solvability of the honeycomb lattice.

I suspect neither will stay open for long. The SLE identification is probably harder and may need another breakthrough, but I think current AI models could attack it cleverly (although I haven't tried)

## Thanks

I'm grateful to OpenAI for releasing such a large body of preprints openly. This work would not exist without them. I'm also grateful to the mathematicians and physicists whose ideas it builds on, from Nienhuis's prediction to Duminil-Copin and Smirnov's proof of the connective constant. Finally, thanks to the people at OpenAI, Anthropic and Google DeepMind who train and run these great AI models.

[mass-preprint]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Mass-and-covering-exponents-for-fixed-length-honeycomb-walks-September-26-2026/main.pdf
