using Chevie;

var catalog = OrdinaryCharacterSelector.GOEven(2, 1, qMod4: 1);
var rows = catalog.Characters(limit: 1000).Items;
var steinberg = rows.Single(r => r.Extension == GOExtension.Positive &&
    r.Connected.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 2 &&
    r.Orthogonal.Negative == null && r.Degree == LaurentPolynomial.Variable.Pow(2));
var reflection = catalog.ClassCatalog(determinantSign: -1)
    .ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"));
var column = catalog.Classes(limit: 1000).Items.Single(c => c.Class.TypeName == reflection.TypeName);
var values = new Dictionary<string, Rational> { ["mu"] = Rational.Zero, ["c"] = Rational.Zero };
var exact = catalog.Specialize(steinberg.Id, column.Id, 9, values, [0]);
Console.WriteLine(exact.Degree); // 81
Console.WriteLine(exact.Value); // 9
var page = catalog.ExpressionPage(steinberg.Id, column.Id, limit: 1);
Console.WriteLine(page.Terms.Items.Count); // 1

// The outer determinant sign is independent of the connected multiplier lift.
var quadratic = rows.Single(r => r.Extension == GOExtension.Positive &&
    r.Connected.Extension == GSOExtension.QuadraticTwist && r.Orthogonal.Positive?.Rank == 2 &&
    r.Orthogonal.Negative == null && r.Degree == LaurentPolynomial.One);
var nonsquare = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1)
    .ClassInfo([new SpPrimary(1, 1, 1)], new SOOddBlock(0, "1"));
var other = catalog.Classes(limit: 1000).Items.Single(c => c.Class.TypeName == nonsquare.TypeName);
var marks = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16), ["x1"] = Rational.Zero };
var point = catalog.Representative(quadratic.Id, other.Id, 9, marks, [1]);
Console.WriteLine(catalog.Specialize(point).Value == -Cyclotomic.RootOfUnity(8)); // True
marks["mu"] = Rational.Zero;
Console.WriteLine(OrdinaryCharacterSelector.GOEven(2, 1, 1).Specialize(point).Value ==
    -Cyclotomic.RootOfUnity(8)); // True
