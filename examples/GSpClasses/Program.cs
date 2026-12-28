using Chevie;

var square = new GSpClassCatalog(6);
var nonsquare = new GSpClassCatalog(6, MultiplierSquareClass.Nonsquare);
Console.WriteLine(square.ClassCount(3));
Console.WriteLine(nonsquare.ClassCount(3));
Console.WriteLine(nonsquare.ClassCount(9));

var catalog = new GSpClassCatalog(4);
var aligned = catalog.ClassInfo([],
    new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(11)"),
    new GSpSelfDualBlock(GSpRoot.Minus, 1, "2(11)"));
var opposite = catalog.ClassInfo([],
    new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(11)"),
    new GSpSelfDualBlock(GSpRoot.Minus, 1, "2(2)"));
Console.WriteLine(aligned.TypeName != opposite.TypeName);
Console.WriteLine(string.Join(" / ", aligned.SimilitudeOrbit.Select(labels => string.Join(", ", labels))));
Console.WriteLine(aligned.ClassSize.Evaluate(3));
// 93
// 45
// 837
// True
// 2(11), 2(11) / 2(2), 2(2)
// 2880
