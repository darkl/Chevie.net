using Chevie;

foreach (var selector in new[] {
    OrdinaryCharacterSelector.GOOdd(1, 3),
    OrdinaryCharacterSelector.GSOOdd(1, 3)
})
{
    // SO(3,3)=PGL(2,3)=S4. Its Steinberg row has degree three.
    var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 &&
        r.NegativeSymbol == null && r.Degree == LaurentPolynomial.Variable);
    var identity = selector.Classes(limit: 100).Items.Single(c =>
        c.Class.OrthogonalClass.Positive.Partition.Count == 3 &&
        c.Class.OrthogonalClass.Positive.Partition.All(p => p == 1));
    var point = selector.Representative(row.Id, identity.Id, 3,
        new Dictionary<string, Rational> { ["c"] = new(1, 2) }, [1]);
    var value = selector.Specialize(point);
    Console.WriteLine(value.Degree);
    Console.WriteLine(value.Value); // The actual scalar is -1, although its multiplier c² is 1.
}
var mixed = OrdinaryCharacterSelector.GSOOdd(3, 3);
var cuspidalLevi = mixed.Characters(limit: 1000).Items.Single(r =>
    r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) && r.PositiveSymbol.Lower.Count == 0 &&
    r.NegativeSymbol == null && r.Orbits is [{ Degree: 1, Sign: 1 }]);
var column = mixed.Classes(limit: 1000).Items.Single(c => c.Label == "+ 1 − split 2,2(11) +1[1]");
var marked = mixed.Representative(cuspidalLevi.Id, column.Id, 7,
    new Dictionary<string, Rational> { ["x1"] = new(1, 6), ["c"] = new(1, 6) }, [1, 1]);
Console.WriteLine(OrdinaryCharacterSelector.GSOOdd(3, 3).Specialize(marked).Value == 3 * Cyclotomic.RootOfUnity(6));
// 3
// -3
// 3
// -3
// True
