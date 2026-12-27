namespace Chevie;

/// <summary>A read-only slice of an ordered catalog.</summary>
/// <typeparam name="T">The family type for this side of the selector.</typeparam>
public sealed class OrdinaryPage<T>
{
    /// <summary>Items in catalog order, starting at the requested offset.</summary>
    public IReadOnlyList<T> Items { get; }

    /// <summary>The offset of the following page, or null at the end of the catalog.</summary>
    public int? NextOffset { get; }

    internal OrdinaryPage(T[] items, int? nextOffset) => (Items, NextOffset) = (Array.AsReadOnly(items), nextOffset);
}

/// <summary>Supply and demand for distinct orbits of a given exact period.</summary>
/// <param name="Degree">Orbit length under the group's Frobenius action.</param>
/// <param name="Required">Number of distinct orbits used, including repeated partitions.</param>
/// <param name="Available">Number of such orbits as a polynomial in q.</param>
public sealed record OrbitCapacity(int Degree, int Required, LaurentPolynomial Available);

/// <summary>A GL or GU family before choosing representatives or a field size.</summary>
public abstract class LinearFamily
{
    internal TypeAJordanData Data { get; }

    /// <summary>Opaque identifier scoped to the catalog version, group, dimension and side.</summary>
    public string Id { get; }

    /// <summary>Ordered orbit lengths and partitions. Repeated entries occupy distinct orbits.</summary>
    public string Label => Data.TypeName;

    /// <summary>Number of characters or classes in this family as a polynomial in q.</summary>
    public LaurentPolynomial Multiplicity => Data.ClassMultiplicity;

    /// <summary>Exact orbit supplies by increasing length for the selected Frobenius action.</summary>
    public IReadOnlyList<OrbitCapacity> Capacities => Data.Capacities;

    internal LinearFamily(string id, TypeAJordanData data)
    {
        Id = id;
        Data = data;
    }
}

/// <summary>One dual primary profile of ordinary irreducible characters.</summary>
/// <typeparam name="TFactor">A GL or GU dual orbit with its unipotent partition.</typeparam>
public sealed class LinearCharacterFamily<TFactor> : LinearFamily
{
    private readonly Lazy<LaurentPolynomial> degree;

    /// <summary>Dual inputs k1, k2, … in argument order, including their cyclic moduli.</summary>
    public IReadOnlyList<TFactor> Factors { get; }

    /// <summary>Common degree of the characters in this family.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal LinearCharacterFamily(string id, TypeAJordanData data, TFactor[] factors, TypeACharacterExpansion expansion)
        : base(id, data)
    {
        Factors = Array.AsReadOnly(factors);
        degree = new(expansion.CharacterDegree);
    }
}

/// <summary>One primary profile of conjugacy classes.</summary>
/// <typeparam name="TClass">The named GL or GU Jordan class.</typeparam>
public sealed class LinearClassFamily<TClass> : LinearFamily
{
    /// <summary>Jordan data on x1, x2, … with the group's field and orbit conditions.</summary>
    public TClass Class { get; }

    /// <summary>Order of the centralizer of a representative in this family.</summary>
    public LaurentPolynomial CentralizerOrder => Data.CentralizerOrder;

    internal LinearClassFamily(string id, TypeAJordanData data, TClass label) : base(id, data) =>
        Class = label;
}
