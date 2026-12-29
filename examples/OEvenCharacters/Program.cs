using Chevie;

var group = OrdinaryCharacterSelector.OEven(2, wittSign: 1, qMod4: 3);
Console.WriteLine(group.CharacterCount(3)); // 25
var rows = group.Characters(limit: 64).Items;
var induced = rows.Single(r => r.Orthogonal.Positive?.IsDegenerate == true
    && r.Orthogonal.Negative == null);
Console.WriteLine(induced.Extension); // Induced
Console.WriteLine(string.Join(", ", induced.Restriction.Select(r => r.Orientation))); // Even, Odd
Console.WriteLine(group.Representative(induced.Id, 3, []).Degree); // 6

var extensions = rows.Where(r => r.Orthogonal.Positive is { Rank: 1, WittSign: 1 }
    && r.Orthogonal.Negative?.Rank == 1).ToArray();
foreach (var row in extensions)
{
    var constituent = row.Orthogonal.Constituent == 0 ? "+" : "-";
    Console.WriteLine($"{constituent} {row.Extension} {row.Degree.Evaluate(3)}");
}

var free = rows.Single(r => r.Orbits is [{ Degree: 2, Sign: 1 }]);
var mark = group.Representative(free.Id, 3, [1]);
var reopened = new OEvenCharacterCatalog(4, wittSign: 1, qMod4: 3);
Console.WriteLine(reopened.Representative(mark).Degree); // 16
