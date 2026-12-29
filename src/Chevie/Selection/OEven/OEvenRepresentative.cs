using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked O±(2n,q) character and class pair for exact replay.</summary>
public sealed class OEvenRepresentative
{
    private readonly OEvenCharacterRepresentative character;
    /// <summary>The original character family with its Clifford choice.</summary>
    public OEvenCharacterFamily Character => character.Character;
    /// <summary>The original class family with its connected frames or two discriminant signs.</summary>
    public OEvenClassFamily Class { get; }
    /// <summary>Validated field size on the selected odd residue.</summary>
    public BigInteger FieldSize => character.FieldSize;
    /// <summary>Supplied rational turns copied under the canonical class names.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues { get; }
    /// <summary>Original integer exponents in dual orbit order.</summary>
    public IReadOnlyList<BigInteger> Exponents => character.Exponents;
    internal IReadOnlyList<Rational> Phases { get; }

    internal OEvenRepresentative(OEvenCharacterRepresentative character, OEvenClassFamily column,
        IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        (this.character, Class) = (character, column);
        var inputs = column.Class.Inputs;
        (Eigenvalues, var phases) = SelectorPhases.Snapshot(eigenvalues, inputs.Count, i => inputs[i].Name);
        column.Class.ValidatePhases(FieldSize, phases);
        Phases = Array.AsReadOnly(phases);
    }
}
