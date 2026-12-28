using System.Globalization;
using System.Numerics;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// SymbolicElementArithmetic.ts (MIT, see PROVENANCE.md).
internal static class CharacterArguments
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    internal static readonly StringComparer NativeOrder = StringComparer.Create(CultureInfo.GetCultureInfo("en-US"), false);
    internal static readonly CharacterArgument One = new CharacterArgument.Constant(1);
    internal static readonly CharacterArgument MinusOne = new CharacterArgument.Constant(-1);
    internal static string Encode(params object[] values) => JsonSerializer.Serialize(values, Json);

    internal static CharacterArgument Multiply(IEnumerable<CharacterArgument> factors)
    {
        var powers = new Dictionary<string, (CharacterArgument Value, int Exponent)>(StringComparer.Ordinal);
        var sign = 1;
        void Visit(CharacterArgument value, int exponent)
        {
            if (exponent == 0) return;
            switch (value)
            {
                case CharacterArgument.Constant c:
                    if (c.Value == -1 && exponent % 2 != 0) sign = -sign;
                    break;
                case CharacterArgument.IntegerPower p: Visit(p.Value, checked(exponent * p.Exponent)); break;
                case CharacterArgument.Product p:
                    foreach (var factor in p.Factors) Visit(factor, exponent);
                    break;
                default:
                    powers[value.Key] = (value, checked(powers.GetValueOrDefault(value.Key).Exponent + exponent));
                    break;
            }
        }
        foreach (var factor in factors) Visit(factor, 1);
        var result = new List<CharacterArgument>();
        if (sign == -1) result.Add(MinusOne);
        foreach (var entry in powers.Values)
            if (entry.Exponent != 0) result.Add(entry.Exponent == 1 ? entry.Value : new CharacterArgument.IntegerPower(entry.Value, entry.Exponent));
        result.Sort((a, b) => NativeOrder.Compare(a.Key, b.Key));
        return result.Count switch { 0 => One, 1 => result[0], _ => new CharacterArgument.Product(result.ToArray()) };
    }
    internal static CharacterArgument Product(params CharacterArgument[] factors) => Multiply(factors);
    internal static CharacterArgument Power(CharacterArgument value, int exponent) =>
        Multiply([new CharacterArgument.IntegerPower(value, exponent)]);

    internal static CharacterArgument Multiplier(GSpClassCatalog catalog) => catalog.Multiplier.Constant is int unit ?
        unit == 1 ? One : MinusOne : new CharacterArgument.Eigenvalue(catalog.Multiplier.Name!, 1);

    internal static CharacterArgument Root(GSpClassCatalog catalog, GSpRoot root)
    {
        var first = catalog.SquareRootName == null ? One :
            new CharacterArgument.Eigenvalue(catalog.SquareRootName, catalog.SquareRootFieldDegree);
        return root == GSpRoot.Minus ? Product(MinusOne, first) : first;
    }

    internal static CharacterArgument Frobenius(CharacterArgument value, int power, GSpJordanClass label)
        => Frobenius(value, power, name => label.Primary.FirstOrDefault(p => p.Name == name), Multiplier(label.Catalog));

    internal static CharacterArgument Frobenius(CharacterArgument value, int power,
        Func<string, GSpTraceOrbit?> orbitAt, CharacterArgument multiplier)
    {
        switch (value)
        {
            case CharacterArgument.Constant: return value;
            case CharacterArgument.EvenSquareRoot: return value;
            case CharacterArgument.IntegerPower p: return Power(Frobenius(p.Value, power, orbitAt, multiplier), p.Exponent);
            case CharacterArgument.Product p: return Multiply(p.Factors.Select(f => Frobenius(f, power, orbitAt, multiplier)));
            case CharacterArgument.Frobenius f: return Frobenius(f.Value, checked(power + f.Power), orbitAt, multiplier);
            case CharacterArgument.Norm n:
                var rest = power % n.ToDegree;
                return rest == 0 ? value : new CharacterArgument.Frobenius(value, rest);
            case CharacterArgument.Eigenvalue x:
                var k = (int)(power % x.FieldDegree);
                if (k == 0) return value;
                var orbit = orbitAt(x.Name);
                if (orbit is { Sign: -1 } && k >= orbit.Degree)
                    return Product(multiplier, Power(Frobenius(value, k - orbit.Degree, orbitAt, multiplier), -1));
                return new CharacterArgument.Frobenius(value, k);
            default: throw new InvalidOperationException("Unknown argument node.");
        }
    }

    internal static string PolynomialKey(LaurentPolynomial value)
    {
        var denominator = BigInteger.One;
        for (var i = value.Valuation; i <= value.Degree; i++)
            denominator = denominator / BigInteger.GreatestCommonDivisor(denominator, value[i].Denominator) * value[i].Denominator;
        var numerator = value * new Rational(denominator);
        return denominator.IsOne ? numerator.ToString() : "(" + numerator + ")/" + denominator.ToString(CultureInfo.InvariantCulture);
    }

    private static Rational EvenRootPhase(CharacterArgument.EvenSquareRoot root, IReadOnlyDictionary<string, Rational> values, BigInteger q)
    {
        var phase = Phase(root.Value, values, q);
        if (!q.IsEven || !(phase * (q - 1)).IsInteger)
            throw new ArgumentException("The unique root requires an even field and a base-field multiplier.");
        return TypeAClassPhases.ModuloOne(phase * (q / 2));
    }

    internal static Rational Phase(CharacterArgument argument, IReadOnlyDictionary<string, Rational> values, BigInteger q) => argument switch
    {
        CharacterArgument.Constant c => c.Value == 1 ? Rational.Zero : new Rational(1, 2),
        CharacterArgument.Eigenvalue x => values[x.Name],
        CharacterArgument.EvenSquareRoot r => EvenRootPhase(r, values, q),
        CharacterArgument.IntegerPower p => p.Exponent * Phase(p.Value, values, q),
        CharacterArgument.Frobenius f => BigInteger.Pow(q, f.Power) * Phase(f.Value, values, q),
        CharacterArgument.Norm n => ((BigInteger.Pow(q, n.FromDegree) - 1) / (BigInteger.Pow(q, n.ToDegree) - 1)) * Phase(n.Value, values, q),
        CharacterArgument.Product p => p.Factors.Aggregate(Rational.Zero, (s, f) => s + Phase(f, values, q)),
        _ => throw new InvalidOperationException("Unknown argument node.")
    };
}
