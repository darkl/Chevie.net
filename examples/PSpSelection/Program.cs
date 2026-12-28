using Chevie;

var selector = OrdinaryCharacterSelector.PSp(1, qMod4: 1);
Console.WriteLine(selector.GroupOrder.Evaluate(9));
Console.WriteLine(selector.ClassCount(9));
var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 &&
    r.NegativeSymbol == null && r.Degree.Evaluate(9) == 9);
var column = selector.Classes(limit: 100).Items.Single(c =>
    c.Orbits is [{ Degree: 1, Sign: -1 }] && c.ScalarOrder == 1);
var point = selector.Representative(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["x1"] = new(1, 10) }, []);
var value = OrdinaryCharacterSelector.PSp(1, qMod4: 1).Specialize(point);
Console.WriteLine(value.Value.Constant);
var negated = selector.Specialize(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["x1"] = new(3, 5) }, []);
Console.WriteLine(value.Value.Equals(negated.Value));
// 360
// 7
// -1
// True
