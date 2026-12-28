using System.Collections.ObjectModel;
using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked point stored by one exponent and turn per free reciprocal orbit.</summary>
/// <remarks>The class and dual orbit order, connected labels and proper orientation are retained.
/// This record supplies formal marks and constructs no finite-field coordinates.</remarks>
public sealed class SOEvenRepresentative
{
    /// <summary>Selected character family and its field-scoped ID.</summary>
    public SOEvenCharacterFamily Character { get; }
    /// <summary>Selected class family and its connected representatives.</summary>
    public SOEvenClassFamily Class { get; }
    /// <summary>Validated field size.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Copied rational turns in the named class chart, with no Frobenius or inversion relabeling.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues { get; }
    /// <summary>Copied integer dual exponents in the character's declared orbit order.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }

    internal SOEvenRepresentative(SOEvenCharacterFamily row, SOEvenClassFamily column, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(eigenvalues);
        ArgumentNullException.ThrowIfNull(exponents);
        (Character, Class, FieldSize) = (row, column, fieldSize);
        Eigenvalues = new ReadOnlyDictionary<string, Rational>(new Dictionary<string, Rational>(eigenvalues, StringComparer.Ordinal));
        Exponents = Array.AsReadOnly(exponents.ToArray());
        var phases = SelectorPhases.Named(Eigenvalues, column.Orbits.Count, i => column.Orbits[i].Name);
        SpCharacterDomain.ValidateOrbits(column.Class.Primary, row.Orbits.Select(o => (o.Degree, o.Sign)).ToArray(),
            fieldSize, phases, Exponents);
    }
}
