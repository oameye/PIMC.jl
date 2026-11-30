# Test potentials. Included by the test files that need them.

# Isotropic harmonic trap with ħ = m = ω = 1, i.e. λ = ħ²/2m = 1/2.
harmonic(r) = 0.5 * sum(abs2, r)

# Optical lattice built from plane waves at the given beam angles, normalised to unit peak intensity.
function normalized_intensity(coord, angles, scale)
    s, c = 0.0, 0.0
    for angle in angles
        r = coord[1] * sin(angle) + coord[2] * cos(angle)
        s += sin(2π * r * scale)
        c += cos(2π * r * scale)
    end
    s /= length(angles)
    c /= length(angles)
    return s * s + c * c
end
