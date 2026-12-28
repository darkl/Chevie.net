namespace Chevie;

/// <summary>An immutable formal multiplicative argument of a torus character.</summary>
/// <remarks>Products, integer powers, Frobenius and field norms remain explicit.
/// Numeric evaluation uses supplied rational turns; no field coordinates are recovered.</remarks>
public abstract class CharacterArgument : IEquatable<CharacterArgument>
{
    internal string Key { get; }
    private protected CharacterArgument(string key) => Key = key;
    /// <summary>Compares the normalized formal structure.</summary>
    public bool Equals(CharacterArgument? other) => other != null && Key == other.Key;
    public override bool Equals(object? obj) => obj is CharacterArgument other && Equals(other);
    public override int GetHashCode() => StringComparer.Ordinal.GetHashCode(Key);
    /// <summary>Formats the formal multiplicative expression.</summary>
    public override string ToString() => this switch
    {
        Constant c => c.Value.ToString(System.Globalization.CultureInfo.InvariantCulture),
        Eigenvalue x => x.Name,
        EvenSquareRoot r => "sqrt_even(" + r.Value + ")",
        IntegerPower p => "(" + p.Value + ")^" + p.Exponent,
        Frobenius f => "F^" + f.Power + "(" + f.Value + ")",
        Norm n => "N_(" + n.FromDegree + "/" + n.ToDegree + ")(" + n.Value + ")",
        Product p => string.Join(" * ", p.Factors),
        _ => throw new InvalidOperationException("Unknown argument node.")
    };

    /// <summary>The constant unit +1 or −1.</summary>
    public sealed class Constant : CharacterArgument
    {
        /// <summary>Unit value.</summary>
        public int Value { get; }
        internal Constant(int value) : base(CharacterArguments.Encode("constant", value)) => Value = value;
    }
    /// <summary>A supplied nonzero eigenvalue in a declared containing field.</summary>
    public sealed class Eigenvalue : CharacterArgument
    {
        /// <summary>Case-sensitive class mark.</summary>
        public string Name { get; }
        /// <summary>Containing extension degree over F_q.</summary>
        public long FieldDegree { get; }
        internal Eigenvalue(string name, long degree) : base(CharacterArguments.Encode("eigenvalue", name, degree)) =>
            (Name, FieldDegree) = (name, degree);
    }
    /// <summary>The unique base-field square root in characteristic two.</summary>
    /// <remarks>At even q the turn is multiplied by q/2 modulo one. This operation
    /// preserves the odd-order multiplicative group and does not halve a rational turn.</remarks>
    public sealed class EvenSquareRoot : CharacterArgument
    {
        /// <summary>Base-field multiplier argument.</summary>
        public CharacterArgument Value { get; }
        internal EvenSquareRoot(CharacterArgument value) : base(CharacterArguments.Encode("even-square-root", value.Key)) => Value = value;
    }
    /// <summary>An exact integral power.</summary>
    public sealed class IntegerPower : CharacterArgument
    {
        /// <summary>Powered argument.</summary>
        public CharacterArgument Value { get; }
        /// <summary>Nonzero integer exponent.</summary>
        public int Exponent { get; }
        internal IntegerPower(CharacterArgument value, int exponent) : base(CharacterArguments.Encode("power", value.Key, exponent)) =>
            (Value, Exponent) = (value, exponent);
    }
    /// <summary>A power of the q-Frobenius.</summary>
    public sealed class Frobenius : CharacterArgument
    {
        /// <summary>Input argument.</summary>
        public CharacterArgument Value { get; }
        /// <summary>Number of q-Frobenius steps.</summary>
        public int Power { get; }
        internal Frobenius(CharacterArgument value, int power) : base(CharacterArguments.Encode("frobenius", value.Key, power)) =>
            (Value, Power) = (value, power);
    }
    /// <summary>A multiplicative field norm, retaining its source and target.</summary>
    public sealed class Norm : CharacterArgument
    {
        /// <summary>Norm argument, which may itself be a product.</summary>
        public CharacterArgument Value { get; }
        /// <summary>Source degree.</summary>
        public int FromDegree { get; }
        /// <summary>Target degree.</summary>
        public int ToDegree { get; }
        internal Norm(CharacterArgument value, int from, int to) : base(CharacterArguments.Encode("norm", value.Key, from, to)) =>
            (Value, FromDegree, ToDegree) = (value, from, to);
    }
    /// <summary>A normalized product in native formal-argument order.</summary>
    public sealed class Product : CharacterArgument
    {
        /// <summary>Nonunit factors, with equal atoms collected.</summary>
        public IReadOnlyList<CharacterArgument> Factors { get; }
        internal Product(CharacterArgument[] factors) : base(CharacterArguments.Encode("product",
            factors.Select(f => f.Key).Order(StringComparer.Ordinal).ToArray())) => Factors = Array.AsReadOnly(factors);
    }
}
