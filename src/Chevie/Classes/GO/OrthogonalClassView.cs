using System.Numerics;

namespace Chevie;

// A filter changes page offsets, never native IDs. Always resolve an ID in
// the original stream, then check the branch and component of the selected view.
internal sealed class OrthogonalClassView<T>
{
    private readonly FamilyStream<T> selected;
    private readonly Func<T, string> idOf;
    private readonly Func<T, OrthogonalClassCount> countOf;
    private readonly Func<T, bool>? includes;
    private readonly int residue;
    private readonly Lazy<LaurentPolynomial> total;

    internal FamilyStream<T> All { get; }
    internal string Prefix { get; }
    internal IEnumerable<T> Families => selected.Replay();
    internal LaurentPolynomial CountFormula => total.Value;

    internal OrthogonalClassView(FamilyIdentity identity, int residue, FamilyStream<T> all,
        Func<T, string> idOf, Func<T, OrthogonalClassCount> countOf, Func<T, bool>? includes)
    {
        (All, this.residue, this.idOf, this.countOf, this.includes) = (all, residue, idOf, countOf, includes);
        Prefix = identity.Prefix("class");
        selected = includes == null ? all : new(all.Replay().Where(includes));
        total = new(() => Families.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + countOf(f).Formula));
    }

    internal OrdinaryPage<T> Page(int offset, int limit) => selected.Page(offset, limit, static f => f);

    internal T Lookup(string id)
    {
        var family = All.Lookup(id, Prefix, idOf);
        if (includes != null && !includes(family))
            throw new ArgumentException("The class lies outside the selected multiplier, component or scope.", nameof(id));
        return family;
    }

    internal IEnumerable<(T Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, residue);
        return Families.Select(f => (Family: f, ClassMultiplicity: countOf(f).Evaluate(fieldSize)))
            .Where(x => x.ClassMultiplicity > 0);
    }

    internal BigInteger Count(BigInteger fieldSize) =>
        Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, x) => sum + x.ClassMultiplicity);
}
