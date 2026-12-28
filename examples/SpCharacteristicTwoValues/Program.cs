using Chevie;

var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(3);
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) && r.PositiveSymbol.Lower.Count == 0 &&
    r.Orbits is [{ Degree: 1, Sign: -1 }]);
var columns = selector.Classes(limit: 1000).Items.Where(c =>
    c.Orbits is [{ Degree: 1, Sign: -1 }] && c.Class.SelfDual?.Rank == 2).ToArray();
var first = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(11)");
var second = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(2)");
var expression = selector.Expression(row.Id, first.Id);
Console.WriteLine(expression.Terms.Count);
var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 5) };
var point = selector.Representative(row.Id, first.Id, 4, turns, [1]);
var value = OrdinaryCharacterSelector.SpCharacteristicTwo(3).Specialize(point);
Console.WriteLine(value.Degree);
var z = Cyclotomic.RootOfUnity(5);
Console.WriteLine(value.Value == 1 - 2 * (z + z.Conjugate()));
var other = selector.Specialize(row.Id, second.Id, 4, turns, [1]);
Console.WriteLine(value.Value + other.Value == 2);
// 3
// 14742
// True
// True
