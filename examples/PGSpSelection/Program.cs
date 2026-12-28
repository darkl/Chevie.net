using Chevie;

var selector = OrdinaryCharacterSelector.PGSp(1, qMod4: 1);
Console.WriteLine(selector.GroupOrder.Evaluate(9));
Console.WriteLine(selector.ClassCount(9));
var row = selector.Characters(limit: 100).Items.Single(r =>
    r.Orbits is [{ Degree: 1, Sign: -1 }] && r.MultiplierSolution == 0);
var column = selector.Classes(limit: 100).Items.Single(c =>
    c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
    c.ScalarOrder == 1 && c.Orbits is [{ Degree: 1, Sign: -1 }]);
var point = selector.Representative(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) }, [2]);
Console.WriteLine(point.MultiplierExponent);
var value = OrdinaryCharacterSelector.PGSp(1, qMod4: 1).Specialize(point);
var z = Cyclotomic.RootOfUnity(10);
Console.WriteLine(value.Value.Equals(-(z + z.Conjugate())));
// 720
// 11
// -1
// True
