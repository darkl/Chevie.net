using Chevie;

var image = OrdinaryCharacterSelector.PSOImageEven(2, wittSign: 1, qMod4: 3);
var adjoint = OrdinaryCharacterSelector.PSOEven(2, wittSign: 1, qMod4: 3);
Console.WriteLine(image.ClassCount(3));   // 14
Console.WriteLine(adjoint.ClassCount(3)); // 25

var rows = image.Characters(limit: 64).Items.Where(r => r.Lift.Constituent != null);
var classes = image.Classes(limit: 64).Items.Where(c =>
    c.Lift.Class.Positive?.Partition.SequenceEqual([3, 1]) == true);
var turns = new Dictionary<string, Rational>();
foreach (var row in rows)
    Console.WriteLine(string.Join(", ", classes.Select(c =>
        image.Specialize(row.Id, c.Id, 3, turns, []).Value)));
// -1, 2
// 2, -1

// Reopen the selected pair and compare the lift with exchanged fixed roots.
var first = rows.First();
var column = classes.First();
var point = image.Representative(first.Id, column.Id, 3, turns, []);
var vector = OrdinaryCharacterSelector.SOEven(2, wittSign: 1, qMod4: 3);
var negative = vector.Classes(limit: 64).Items.Single(c =>
    c.Class.Negative?.UnipotentLabel == column.Lift.Class.Positive!.UnipotentLabel);
var other = vector.Representative(first.Lift.Id, negative.Id, 3, turns, []);
var reopened = OrdinaryCharacterSelector.PSOImageEven(2, wittSign: 1, qMod4: 3);
Console.WriteLine(reopened.Specialize(point).Value == image.SpecializeLift(other).Value); // True
var page = reopened.ExpressionPage(first.Id, column.Id, limit: 1);
Console.WriteLine(page.Terms.Items.Count); // 1
