SUPPLEMENTARY MATERIAL
"The harmonic oscillator for Moyal products built from vector fields"
D. Ousmane Samary

These programs carry out step 4 in the proof of Theorem 8.7 (no common
solution at fixed omega), with exact arithmetic on rational numbers.

  certificate_module.py          writes the linear system: 56 equations for the
                                 45 Taylor coefficients of order at most 8
  certificate_module_N8.sing     the resulting input file for Singular
  certificate_module_output.txt  the output of Singular
  certificat.py                  independent program, with another method
                                 (compatibility conditions, order by order)

1. Main check
     python3 certificate_module.py 8      writes s8.sing, which is identical
                                          to certificate_module_N8.sing
     Singular -q s8.sing
   The final 0 means that the 56 rows generate the whole module, so that all
   the Taylor coefficients vanish when h is not zero.

2. Independent check
     python3 certificat.py
   It writes two temporary files, com9.pkl and M9.pkl, in the current folder.

Needs Python 3, sympy (for certificat.py) and Singular (www.singular.uni-kl.de).
Each check takes less than a minute.

Names in the programs: p and q stand for the Fourier variables k and l of
the article, g for the transform of f, F for E', and b = theta/2.
The comments of certificat.py are in French.
