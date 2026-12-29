using System.Numerics;

namespace Chevie;

// Isometries.ts (MIT, PROVENANCE.md). The label and spectrum use the full
// scalar order. Centralizers and class sizes use the order in the chosen group.
internal readonly record struct IsometryScalarOrbit(ReciprocalProfile Profile, bool SelfDualFixed,
    int FullOrder, int Order, LaurentPolynomial Multiplicity)
{
    internal OrthogonalClassCount Count => new(Multiplicity, Profile.Supply.Capacities);
    internal string Label(string lift) => lift + " scalar " + FullOrder;
    internal LaurentPolynomial Centralizer(LaurentPolynomial lift) => Order == 2 ? lift : lift * new Rational(1, 2);
    internal LaurentPolynomial Size(LaurentPolynomial lift) => Order == 1 ? lift : lift * new Rational(1, 2);

    internal void ValidateStabilizer(BigInteger q, IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        // Distinct fixed-space labels already force a free orbit. The lift
        // has checked the periods and disjointness of all free primaries.
        if (!SelfDualFixed) return;
        var profile = Profile;
        var primary = profile.Primary.Select((block, i) => (profile.Orbits[i].Name, block));
        var spectrum = ReciprocalScalarAction.Spectrum(primary, q, eigenvalues);
        ReciprocalScalarAction.Validate(spectrum, SelfDualFixed, FullOrder, nameof(eigenvalues));
    }
}
