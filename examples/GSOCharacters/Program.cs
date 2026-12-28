using Chevie;

foreach (var witt in new[] { 1, -1 })
{
    var catalog = OrdinaryCharacterSelector.GSOEven(2, witt, qMod4: 1);
    Console.WriteLine(catalog.CharacterCount(9));
    var induced = catalog.Characters(limit: 1000).Items.Single(r =>
        r.Extension == GSOExtension.Induced &&
        r.Orthogonal.Positive?.Rank == 1 && r.Orthogonal.Positive.WittSign == 1 &&
        r.Orthogonal.Negative?.Rank == 1);
    Console.WriteLine(induced.Degree.Evaluate(9));
    Console.WriteLine(string.Join(", ", induced.Restriction.Select(r => r.Constituent)));
}
// 808
// 100
// 0, 1
// 664
// 82
// 0, 1

var selector = OrdinaryCharacterSelector.GSOEven(3, 1, qMod4: 3);
var row = selector.Characters(limit: 1000).Items.First(r =>
    r.Orbits.Count == 1 && r.Orbits[0].Sign == -1 &&
    r.Orbits[0].Partition.SequenceEqual(new[] { 2 }) &&
    r.Orthogonal.Positive?.Rank == 1);
var point = selector.Representative(row.Id, 27, [29, -1]);
Console.WriteLine(row.Coordinates[0].MultiplierPower);
Console.WriteLine(row.Inputs[^1].Modulus.Evaluate(27));
Console.WriteLine(row.Coordinates[^1].Modulus.Evaluate(27));
Console.WriteLine(string.Join(", ", point.Exponents));
Console.WriteLine(OrdinaryCharacterSelector.GSOEven(3, 1, 3).Representative(point).Degree == point.Degree);
// 2
// 13
// 26
// 29, -1
// True
