using System.Numerics;

namespace Chevie;

/// <summary>An immutable valid marked point of finite-image PSp over an odd field.</summary>
/// <remarks>Class turns are supplied on the canonical Sp lift. The representative keeps
/// the individual rational labels, ordered dual symbols and decorated scalar stratum.</remarks>
public sealed class PSpRepresentative
{
    internal IReadOnlyList<Rational> Phases { get; }
    internal (long Prime, int Exponent) Field { get; }
    /// <summary>Selected center-trivial individual character family and replay ID.</summary>
    public PSpCharacterFamily Character { get; }
    /// <summary>Selected canonical class family and its scalar order.</summary>
    public PSpClassFamily Class { get; }
    /// <summary>Validated odd prime power on the selected residue branch.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Copied case-sensitive class turns in the canonical lift chart.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues { get; }
    /// <summary>Copied unreduced free determinant starts, including their parity marks.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }

    internal PSpRepresentative(PSpCharacterFamily row, PSpClassFamily column, int residue, BigInteger q,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(q, residue);
        var field = PrimePower.Validate(q, native: true);
        var digits = exponents?.ToArray() ?? throw new ArgumentNullException(nameof(exponents));
        ReciprocalDescent.ValidateParity(row.QuadraticSigns, digits, nameof(exponents));
        var (values, phases) = SelectorPhases.Snapshot(eigenvalues, column.Inputs.Count, i => column.Inputs[i].Name);
        SpCharacterDomain.ValidateOrbits(column.Lift.Primary, row.Orbits.Select(o => (o.Degree, o.Sign)).ToArray(),
            q, phases, digits);
        SymplecticScalarAction.Validate(column, q, values);
        (Character, Class, FieldSize, Eigenvalues) = (row, column, q, values);
        Field = ((long)field.Characteristic, field.Exponent);
        Phases = Array.AsReadOnly(phases);
        Exponents = Array.AsReadOnly(digits);
    }
}
