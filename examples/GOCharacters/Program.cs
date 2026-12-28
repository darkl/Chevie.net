using Chevie;

foreach (var witt in new[] { 1, -1 })
{
    var catalog = OrdinaryCharacterSelector.GOEven(2, witt, qMod4: 1);
    Console.WriteLine(catalog.CharacterCount(9));
    Console.WriteLine(catalog.CharacterCount(9) == catalog.ClassCount(9));
    var quotient = catalog.Characters(limit: 1000).Items.Where(r =>
        r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Negative == null &&
        r.Degree == LaurentPolynomial.One);
    Console.WriteLine(string.Join(", ", quotient.Select(r => $"{(int)r.Connected.Extension}/{(int)r.Extension}")));
}
// 524
// True
// 1/1, 1/-1, -1/1, -1/-1
// 452
// True
// 1/1, 1/-1, -1/1, -1/-1

var split = OrdinaryCharacterSelector.GOEven(2, 1, 3);
var multiplierPair = split.Characters(limit: 1000).Items.Single(r =>
    r.Orthogonal.Positive == null && r.Orthogonal.Negative?.Rank == 2 && r.Degree == (LaurentPolynomial)2);
Console.WriteLine(multiplierPair.GraphAction);
Console.WriteLine(multiplierPair.Restriction.Count);
Console.WriteLine(multiplierPair.OrthogonalRestriction[0].Id == multiplierPair.OrthogonalRestriction[1].Id);
// Multiplier
// 2
// True

// Unreduced unitary starts retain the multiplier relation and both extension marks.
var unitary = OrdinaryCharacterSelector.GOEven(3, 1, 3);
var row = unitary.Characters(limit: 1000).Items.First(r =>
    r.Extension == GOExtension.Positive && r.Connected.Extension == GSOExtension.Marked &&
    r.Orbits.Count == 1 && r.Orbits[0].Sign == -1 && r.Orbits[0].Partition.SequenceEqual(new[] { 2 }) &&
    r.Orthogonal.Positive?.Rank == 1);
var point = unitary.Representative(row.Id, 27, [29, -1]);
Console.WriteLine(string.Join(", ", point.Exponents));
Console.WriteLine(row.Coordinates[0].MultiplierPower);
Console.WriteLine(OrdinaryCharacterSelector.GOEven(3, 1, 3).Representative(point).Degree == point.Degree);
// 29, -1
// 2
// True
