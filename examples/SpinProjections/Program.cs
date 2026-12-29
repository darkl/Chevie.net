using Chevie;

var v = new SpinVectorClass(3, [new SpinFixedPrimary(1, [5, 1], [1, 1])]);
var fiber = v.LiftFiber();
Console.WriteLine(fiber.OmegaClassCount);              // 2
Console.WriteLine(fiber.Representatives.Count);        // 4
Console.WriteLine(fiber.CentralizerOrder.Evaluate(3)); // 108

var outside = new SpinProjectionCatalog(3, qMod8: 1, spinorNorm: -1);
var family = outside.Families.Single(f => f.Orbits.Label == "GL1[1|]");
var point = outside.Family(family.Id).Representative(9, [1]);
Console.WriteLine(point.Projection.SpinorNorm); // -1
Console.WriteLine(point.FreePhases.Single());   // 1/8
