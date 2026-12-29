using Chevie;

var group = new OEvenClassCatalog(4, wittSign: 1, qMod4: 3);
Console.WriteLine(group.ClassCount(3)); // 25
var pair = group.ClassInfo([], new SOEvenBlock(2, 1, "11,2"));
Console.WriteLine(string.Join(" / ", pair.ConnectedClasses
    .Select(c => c.Positive!.UnipotentLabel))); // 11,2 / 2,11

var reflection = group.ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"),
    negativeDiscriminantSign: 1);
Console.WriteLine(reflection.PositiveDiscriminantSign); // -1
Console.WriteLine(reflection.ClassSize.Evaluate(3)); // 12

var outer = new OEvenClassCatalog(4, wittSign: 1, qMod4: 3, determinantSign: -1);
var family = outer.ClassTypes.Single(f => f.Label == reflection.Label);
Console.WriteLine(outer.ClassCount(3)); // 10
Console.WriteLine(group.Class(family.Id).Label == reflection.Label); // True

var reciprocal = group.ClassInfo([new SpPrimary(1, -1, 1)],
    new SOOddBlock(0, "1"), new SOOddBlock(0, "1"), negativeDiscriminantSign: -1);
reciprocal.ValidateRepresentative(3, new Dictionary<string, Rational> { ["x1"] = new(1, 4) });
Console.WriteLine(reciprocal.Multiplicity(3)); // 1
