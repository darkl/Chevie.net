using Chevie;

var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(3);
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) && r.PositiveSymbol.Lower.Count == 0 &&
    r.Orbits is [{ Degree: 1, Sign: -1 }]);
var columns = selector.Classes(limit: 1000).Items.Where(c =>
    c.Class.SelfDual?.Rank == 2 && c.Orbits is [{ Degree: 1, Sign: -1 }]).ToArray();
var first = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(11)");
var second = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(2)");
// At q=4, the unique root of mu=zeta3 is zeta3^2.
var marks = new Dictionary<string, Rational>
{
    ["mu"] = new(1, 3),
    ["x1"] = new Rational(1, 5) + new Rational(2, 3)
};
var expression = selector.Expression(row.Id, first.Id);
Console.WriteLine(expression.Terms.Count);
var point = selector.Representative(row.Id, first.Id, 4, marks, [1, 1]);
var value = OrdinaryCharacterSelector.GSpCharacteristicTwo(3).Specialize(point);
Console.WriteLine(value.Degree);
var z = Cyclotomic.RootOfUnity(5);
var omega = Cyclotomic.RootOfUnity(3);
Console.WriteLine(value.Value == omega * (1 - 2 * (z + z.Conjugate())));
Console.WriteLine(value.Value + selector.Specialize(row.Id, second.Id, 4, marks, [1, 1]).Value == 2 * omega);
// 3
// 14742
// True
// True
