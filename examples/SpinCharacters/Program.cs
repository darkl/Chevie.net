using Chevie;

var spin = new SpinCharacterCatalog(3, qMod8: 1);
var first = spin.Page(limit: 1).Items.Single();
var row = spin.Family(first.Id).Representative(9);
Console.WriteLine($"{row.Degree} {row.CoveringSign} {row.Mark.Spinor}"); // 5 1 1
Console.WriteLine(spin.Rows(9).Count(r => r.ProjectiveOmega));          // 7

var image = new SpinCharacterCatalog(8, qMod8: 1, image: SpinImage.HalfSpinImage1);
var family = image.Families.First(f => f.Sources.Count == 2 &&
    f.Sources[0].Exceptional.SequenceEqual([1, 1]) &&
    f.Orbits.Coordinates is [{ Pool: { Degree: 2, Sign: 1 }, First: [1] }]);
var a = family.Representative(9, [2]);
var b = family.Representative(9, [3]);
Console.WriteLine($"{a.Source.Orientation} {b.Source.Orientation}"); // -1 1
Console.WriteLine($"{a.Volumes[0]} {a.Volumes[1]}");                 // -1 1
