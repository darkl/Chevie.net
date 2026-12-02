using Chevie;

var half = new Rational(1, 2);
var q = LaurentPolynomial.Variable;
if (half + half != Rational.One || ((q - 1) * (q + 1)).Evaluate(3) != 8)
    throw new InvalidOperationException("Installed package arithmetic check failed.");
Console.WriteLine("Exact arithmetic: 1/2 + 1/2 = 1; (q^2 - 1)(3) = 8.");
var e3 = Cyclotomic.RootOfUnity(3);
if (e3 + e3.Conjugate() != -1 || e3 * e3.Inverse() != 1)
    throw new InvalidOperationException("Installed package cyclotomic check failed.");
Console.WriteLine("Cyclotomics: E(3) + conjugate(E(3)) = -1.");
