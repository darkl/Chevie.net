using Chevie;

var v = new SpinVectorClass(3, [new SpinFixedPrimary(1, [5, 1], [1, 1])]);
var fusion = new SpinClassFusion(v);
var next = fusion.Translate(new SpinFusionMarks(0, 1, 1), SpinCentralElement.V0);
Console.WriteLine(fusion.Translate(next, SpinCentralElement.V0).Lift); // -1
var image = fusion.Branches.Single().ProjectiveOmega;
Console.WriteLine(image.Orbits.Count);                  // 2
Console.WriteLine(image.CentralizerOrder.Evaluate(3)); // 27

var catalog = new SpinClassCatalog(4, qMod8: 3, image: SpinImage.ProjectiveOmega);
var first = catalog.Page(limit: 1).Items.Single();
Console.WriteLine(catalog.Family(first.Id).Representative(3).ClassSize); // 3
Console.WriteLine(catalog.ClassNumber.Evaluate(3));                     // 16
