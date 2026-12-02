using System.Numerics;
using System.Text.Json;
using Chevie;

if (args.Length != 2 || args[0] is not ("--rootdata" or "--foundations"))
    throw new ArgumentException("Usage: CoxeterParity --rootdata|--foundations /path/to/reference.ndjson");

var factories = new Dictionary<string, Func<int, CoxeterGroup>>
{
    ["A"] = CoxeterGroup.A, ["B"] = CoxeterGroup.B, ["C"] = CoxeterGroup.C,
    ["D"] = CoxeterGroup.D, ["E"] = CoxeterGroup.E,
    ["F"] = _ => CoxeterGroup.F4(), ["G"] = _ => CoxeterGroup.G2()
};
var cases = 0;
var labels = new HashSet<string>();
var comparisons = 0;
var comparedElements = 0;
var bruhatPairs = 0;
var caseName = "";
void Check(bool condition, string property)
{
    if (!condition) throw new InvalidOperationException($"{caseName}: {property} disagrees with CHEVIE.");
    comparisons++;
}
int[] Integers(JsonElement data) => data.EnumerateArray().Select(x => x.GetInt32()).ToArray();
BigInteger Integer(JsonElement data) => BigInteger.Parse(data.ValueKind == JsonValueKind.String ? data.GetString()! : data.GetRawText());
Root RootValue(JsonElement data) => new(data.EnumerateArray().Select(Integer).ToArray());
void CheckElement(CoxeterElement element, JsonElement data)
{
    Check(element.Length == data.GetProperty("length").GetInt32(), "element length");
    Check(element.Order == Integer(data.GetProperty("order")), "element order");
    Check(element.ReducedWord.SequenceEqual(Integers(data.GetProperty("word"))), "reduced word");
    Check(element.RootPermutation.SequenceEqual(Integers(data.GetProperty("permutation"))), "root permutation");
    comparedElements++;
}

foreach (var line in File.ReadLines(args[1]))
{
    var prefix = args[0] == "--rootdata" ? "TSCHEVIE_PARITY " : "CHEVIENET_COXETER ";
    var content = line.StartsWith(prefix, StringComparison.Ordinal) ? line[prefix.Length..] : line;
    if (string.IsNullOrWhiteSpace(content)) continue;
    using var document = JsonDocument.Parse(content);
    var data = document.RootElement;
    CoxeterGroup group;
    if (args[0] == "--rootdata")
    {
        var spec = data.GetProperty("spec");
        if (spec[0].GetString() != "coxgroup" || spec[3].GetBoolean()) continue;
        var family = spec[1].GetString()!;
        var rank = spec[2].GetInt32();
        caseName = family + rank;
        group = factories[family](rank);
    }
    else
    {
        Check(data.GetProperty("schema").GetString() == "chevie-net-coxeter-v1", "schema");
        caseName = data.GetProperty("label").GetString()!;
        if (caseName == "A2xG2") group = CoxeterGroup.Product(CoxeterGroup.A(2), CoxeterGroup.G2());
        else if (caseName == "B3-reordered")
        {
            var original = CoxeterGroup.B(3).Cartan;
            int[] order = [2, 0, 1];
            var matrix = new int[3, 3];
            for (var i = 0; i < 3; i++)
                for (var j = 0; j < 3; j++) matrix[i, j] = original[order[i], order[j]];
            group = new(new CartanMatrix(matrix));
        }
        else group = factories[caseName[..1]](int.Parse(caseName[1..]));
    }
    Check(labels.Add(caseName), "unique case label");
    Check(group.Rank == data.GetProperty("rank").GetInt32(), "rank");
    var cartan = data.GetProperty("cartan");
    Check(cartan.GetArrayLength() == group.Rank, "Cartan dimension");
    for (var i = 0; i < group.Rank; i++)
        for (var j = 0; j < group.Rank; j++)
            Check(group.Cartan[i, j] == cartan[i][j].GetInt32(), $"Cartan[{i},{j}]");
    var degrees = Integers(data.GetProperty("degrees"));
    Check(group.Degrees.SequenceEqual(degrees.Order()), "reflection degrees");
    Check(group.Order == degrees.Aggregate(BigInteger.One, (a, b) => a * b), "group order from degrees");
    var roots = data.GetProperty("roots").EnumerateArray().Select(RootValue).ToArray();
    Check(group.Roots.Count == roots.Length, "root count");
    var rootIndex = roots.Select((r, i) => (r, i)).ToDictionary(pair => pair.r, pair => pair.i);
    Check(group.Roots.All(rootIndex.ContainsKey), "root coordinates");
    var generators = data.GetProperty("generators");
    Check(generators.GetArrayLength() == group.Rank, "generator count");
    for (var s = 0; s < group.Rank; s++)
    {
        var permutation = group.Generator(s).RootPermutation;
        Check(generators[s].GetArrayLength() == roots.Length, "generator dimension");
        for (var i = 0; i < roots.Length; i++)
        {
            var sourceIndex = rootIndex[group.Roots[i]];
            var expectedRoot = roots[generators[s][sourceIndex].GetInt32()];
            Check(group.Roots[permutation[i]].Equals(expectedRoot), "generator root image");
        }
    }
    if (args[0] == "--foundations")
    {
        Check(group.Roots.SequenceEqual(roots), "canonical root ordering");
        Check(group.Order == Integer(data.GetProperty("order")), "group order");
        Check(group.PositiveRootCount == data.GetProperty("positiveRoots").GetInt32(), "positive root count");
        CheckElement(group.LongestElement, data.GetProperty("longest"));
        foreach (var sample in data.GetProperty("samples").EnumerateArray())
            CheckElement(group.FromWord(Integers(sample.GetProperty("input"))), sample.GetProperty("value"));
        var expectedElements = data.GetProperty("elements");
        if (expectedElements.GetArrayLength() > 0)
        {
            var elements = expectedElements.EnumerateArray().Select(e => group.FromWord(Integers(e.GetProperty("word")))).ToArray();
            Check(elements.Length == (int)group.Order, "enumerated group size");
            Check(elements.ToHashSet().SetEquals(group.EnumerateElements()), "all elements");
            for (var i = 0; i < elements.Length; i++)
            {
                CheckElement(elements[i], expectedElements[i]);
                for (var j = 0; j < elements.Length; j++)
                {
                    Check(elements[i].IsBruhatLessThanOrEqualTo(elements[j]) == data.GetProperty("bruhat")[i][j].GetBoolean(), "Bruhat order");
                    bruhatPairs++;
                }
            }
        }
    }
    cases++;
}
var expectedCaseCount = args[0] == "--rootdata" ? 23 : 25;
if (cases != expectedCaseCount) throw new InvalidOperationException($"Expected {expectedCaseCount} reference groups, checked {cases}.");
Console.WriteLine($"CHEVIE parity passed: {cases} groups, {comparisons} exact checks, {comparedElements} elements, {bruhatPairs} Bruhat pairs.");
