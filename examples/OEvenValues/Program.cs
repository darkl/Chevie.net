using Chevie;

var group = OrdinaryCharacterSelector.OEven(2, wittSign: 1, qMod4: 1);
var rows = group.Characters(limit: 64).Items;
var row = rows.Single(r => r.Extension == OEvenExtension.Positive
    && r.Orthogonal.SpinorTwist && r.Degree == LaurentPolynomial.Variable.Pow(2));
foreach (var beta in new[] { 1, -1 })
{
    var reflection = group.ClassCatalog().ClassInfo([], new SOOddBlock(1, "11"),
        new SOOddBlock(0, "1"), negativeDiscriminantSign: beta);
    var trace = group.Expression(row.Id, reflection);
    var value = trace.Specialize(9, new Dictionary<string, Rational>(), []);
    Console.WriteLine($"{trace.Terms.Single().Coefficient} at 9 gives {value.Value}");
}
// q at 9 gives 9
// -q at 9 gives -9

// Two split free pairs give the two permutations and four sign choices.
var induced = rows.Single(r => r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
var split = group.Classes(limit: 64).Items.Single(c =>
    c.Class.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
var page = group.ExpressionPage(induced.Id, split.Id, limit: 2);
Console.WriteLine(page.Terms.NextOffset); // 2
var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(2, 8) };
var point = group.Representative(induced.Id, split.Id, 9, roots, [1, 2]);
var reopened = new OEvenCharacterCatalog(4, wittSign: 1, qMod4: 1);
var exact = reopened.Specialize(point);
Console.WriteLine(exact.Terms.Count); // 8
var z = Cyclotomic.RootOfUnity(8);
Console.WriteLine(exact.Value == 2 * (z.Pow(3) - z)); // True
