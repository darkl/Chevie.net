using Chevie;

// Replay a complete selected pair in both the native selector and a reopened catalog.
var selector = OrdinaryCharacterSelector.GSOEven(2, -1, qMod4: 3);
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 2 &&
    r.Degree == LaurentPolynomial.Variable.Pow(2));
var column = selector.Classes(limit: 1000).Items.Single(c =>
    c.Class.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
    c.Class.Exchanged is { Rank: 1, WittSign: -1 } &&
    c.Class.FullScalarOrder == 2 && c.Class.Orientation == SOOrientation.Even);
var values = new Dictionary<string, Rational> { ["mu"] = new(1, 2), ["c"] = new(1, 4) };
var point = selector.Representative(row.Id, column.Id, 3, values, [1]);
var page = selector.ExpressionPage(row.Id, column.Id, limit: 1);
Console.WriteLine(page.Terms.Items.Single().Coefficient);
Console.WriteLine(OrdinaryCharacterSelector.GSOEven(2, -1, 3).Specialize(point).Value);
// -1
// 1

// A unitary determinant period carries a multiplier character.
var unitary = selector.Characters(limit: 1000).Items.First(r =>
    r.Extension == GSOExtension.Marked && r.Orthogonal.Orientation == SOOrientation.Even &&
    r.Orthogonal.Factors is [{ Degree: 2, Sign: -1 }]);
var label = selector.ClassCatalog(MultiplierSquareClass.Nonsquare)
    .ClassInfo([new(2, -1, 1)], orientation: SOOrientation.Even);
values["x1"] = new(1, 20);
var expression = selector.Expression(unitary.Id, label);
var first = expression.Specialize(3, values, [1, 0]);
var shifted = expression.Specialize(3, values, [11, -1]);
Console.WriteLine(first.Value == shifted.Value);
Console.WriteLine(first.Value == -(Cyclotomic.RootOfUnity(20).Pow(3) + Cyclotomic.RootOfUnity(20).Pow(7)));
// True
// True

// The split D4 nonuniform term is nonzero on this quadratic return over F_(9²).
var nonuniform = OrdinaryCharacterSelector.GSOEven(4, 1, qMod4: 1);
var cusp = nonuniform.Characters(limit: 10_000).Items.Single(r =>
    r.Extension == GSOExtension.Marked && r.Orthogonal.Negative == null &&
    r.Orthogonal.Positive?.Symbol.Upper.SequenceEqual(new[] { 0, 1, 2, 3 }) == true &&
    r.Orthogonal.Positive.Symbol.Lower.Count == 0);
var returned = nonuniform.ClassCatalog(MultiplierSquareClass.Nonsquare)
    .ClassInfo([], new(2, 1, "2,2(11)"), fullScalarOrder: 2);
var f = nonuniform.Expression(cusp.Id, returned);
Console.WriteLine(string.Join(", ", f.Terms.Select(t => t.Coefficient.Evaluate(9))));
Console.WriteLine(f.Specialize(9, new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16) }, [0]).Value);
// -1/2, -81/2
// -41
