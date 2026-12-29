using Chevie;

var image = OrdinaryCharacterSelector.POImageEven(2, wittSign: 1, qMod4: 1);
var row = image.Characters(limit: 64).Items.Single(r =>
    r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
    r.QuadraticSigns is [-1, -1]);
var column = image.Classes(limit: 64).Items.Single(c =>
    c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
    c.ScalarOrder == 2);

var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(3, 8) };
var point = image.Representative(row.Id, column.Id, 9, roots, [1, 3]);
var trace = image.Specialize(point);
Console.WriteLine(trace.Terms.Count); // 8
Console.WriteLine(trace.Value);       // 4

// Each pair moves to the other pair under negation.
var cover = OrdinaryCharacterSelector.OEven(2);
var negative = roots.ToDictionary(t => t.Key, t => t.Value + new Rational(1, 2));
var other = cover.Representative(row.Lift.Id, column.Lift.Id, 9, negative, [1, 3]);
Console.WriteLine(image.SpecializeLift(other).Value == trace.Value); // True

var reopened = OrdinaryCharacterSelector.POImageEven(2);
var page = reopened.ExpressionPage(row.Id, column.Id, limit: 2);
Console.WriteLine(page.Terms.NextOffset); // 2
Console.WriteLine(reopened.Specialize(point).Value == trace.Value); // True
