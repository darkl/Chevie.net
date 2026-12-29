using Chevie;

var catalog = SpinOrbitCatalog.Dual(rank: 2, qMod8: 1, coveringSign: -1);
var family = catalog.Families.Single(f => f.Label == "U1*[1|1]");
var point = catalog.Family(family.Id).Representative(9, [1]);
Console.WriteLine(family.Count(9));   // 2
Console.WriteLine(point.Multiplier); // 1/8
Console.WriteLine(point.Phases[0]);  // 13/80

var vector = SpinOrbitCatalog.Vector(rank: 1, qMod8: 7);
var split = vector.Families.Single(f => f.Label == "GL1[1|]");
Console.WriteLine(split.Representatives(7).Single().Phases[0]); // 1/3
