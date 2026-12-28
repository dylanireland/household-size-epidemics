# Stochastically larger households do not always make an epidemic larger

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10472](https://hexagonmath.org/2612.10472).

Infections spread well inside households. So one expects a larger epidemic where the households are larger. F. Ball, T. Britton
and P. Neal proved this in 2025 for a general model in which all households have the same size, and conjectured it for households
of different sizes [1]. The paper in this repository, [paper.tex](paper.tex), shows that the answer depends on how household sizes
are counted.

## The question

In the model every infected person makes a random number of contacts with random persons of the whole population, and a random
number of contacts with random other members of the own household. A contacted person gets infected, if this has not happened
before, and does the same.

Take two populations in which persons behave in the same way. The households in population 2 are larger in the following sense: for every
number s, the part of the households with more than s members is at least as large as in population 1. Is a major outbreak then more
likely in population 2, and does it infect a larger part of the population?

## The answer

It is no if "part" means part of all households, which is the usual way to describe household sizes. Here is an example.

- In population 1 half of the households have 1 member and half of them have 4.
- In population 2 half of the households have 2 members and half of them have 4.

Assume for simplicity that an infection always spreads to the whole household. How many persons does it reach on average if it hits a
random person?

- Population 1: of every 5 persons 1 lives alone and 4 live in a household of 4. The mean is (1*1 + 4*4)/5 = 3.4.
- Population 2: of every 6 persons 2 live in a household of 2 and 4 in a household of 4. The mean is (2*2 + 4*4)/6 = 3.33.

So the infection spreads better in population 1. Going from population 1 to population 2 means adding one person to every household of
1. No household gets smaller. But the large households, where most of the infections take place, now have a smaller share of all
persons, and an infection from outside hits them less often.

The paper has the exact numbers for a version in which the infection does not always reach the whole household. The effect can be
large. In the next example 5 percent of all households have 60 members, for example homes, and the others have 1 member in population 1
and 10 members in population 2. An infected person makes 4 contacts on average inside the household. The table shows which part of the
population is infected in a major outbreak, depending on the mean number of contacts outside the household.

| contacts outside | population 1 | population 2 |
| --- | --- | --- |
| 0.020 | no major outbreak | no major outbreak |
| 0.030 | 33 % | no major outbreak |
| 0.047 | 62 % | no major outbreak |
| 0.060 | 69 % | 21 % |
| 0.100 | 75 % | 52 % |
| 0.150 | 77 % | 72 % |
| 0.200 | 78 % | 84 % |

There are even examples in which almost everybody is infected in population 1, while no major outbreak is possible in population 2.

The answer is yes if "part" means part of all persons, so that a household of 4 counts four times. This follows from two lemmas of Ball,
Britton and Neal. For the final size one needs the same assumption as they do, which holds in the usual models.

The article [1] does not say which way of counting is meant.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about 15 seconds. The last line has to be CONFIRMED. The program
goes through all possible contacts in households of up to 4 persons, computes the numbers of the examples with exact fractions, and
tests the lemmas of the paper for households of up to 8 persons.

    python3 second_check.py

This takes about 10 seconds. It shares no code with the first program, computes the same numbers in another way, and also runs the
epidemic by its rules, person by person, in two populations of about 240000 persons with the household sizes of the table above. Both
programs run on GitHub after every change. The proofs do not use them. The file [values.json](values.json) has the numbers of the
examples.

## Earlier work

- F. Ball, T. Britton and P. Neal [1] proved the statement for households of equal size and made the conjecture. The proof for sizes
  counted by persons uses their lemmas.
- That the spread depends on the mean of the squared household size, divided by the mean household size, was known. N. G. Becker and
  K. Dietz [2] studied diseases that infect whole households, and P. Dönges and others [3] have a formula of this kind.
- F. Ball and D. Sirl [4] describe how to compute the size of an epidemic in a related model with households of different sizes.

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

Exactly which changes of the household sizes make every epidemic of this kind larger? It is enough that the sizes increase if they are
counted by persons. The paper has another sufficient condition and a necessary one, but there is a gap between them.

1. F. Ball, T. Britton and P. Neal, [Household epidemic models revisited](https://arxiv.org/abs/2505.17890v1), preprint, version 1,
   23 May 2025, Section 6.
2. N. G. Becker and K. Dietz, [The effect of household distribution on transmission and control of highly infectious
   diseases](https://doi.org/10.1016/0025-5564(94)00055-5), *Math. Biosci.* 127 (1995), 207-219.
3. P. Dönges, T. Götz, N. Kruchinina, T. Krüger, K. Niedzielewski, V. Priesemann and M. Schäfer, [SIR model for
   households](https://arxiv.org/abs/2301.04355), *SIAM J. Appl. Math.* 84 (2024), 1460-1481.
4. F. Ball and D. Sirl, [Evaluation of vaccination strategies for SIR epidemics on random networks incorporating household
   structure](https://arxiv.org/abs/1611.04818), *J. Math. Biol.* 76 (2018), 483-530.

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this
work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
