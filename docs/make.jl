using Pkg
Pkg.activate(@__DIR__)
Pkg.develop(PackageSpec(path = joinpath(@__DIR__, "..")))
Pkg.instantiate()

using Documenter, CliffordGeometry

DocMeta.setdocmeta!(CliffordGeometry, :DocTestSetup, :(using CliffordGeometry); recursive = true)

makedocs(
    sitename = "CliffordGeometry.jl",
    repo = Remotes.GitHub("ATell-SoundTheory", "CliffordGeometry.jl"),
    modules = [CliffordGeometry],
    checkdocs = :exports,
    warnonly = [:missing_docs],
    pages = [
        "Home" => "index.md",
        "Frontends" => [
            "PGA2D: plane geometry" => "pga2d.md",
            "PGA3D: space geometry" => "pga3d.md",
            "CGA2D: circles" => "cga2d.md",
            "CGA3D: spheres" => "cga3d.md",
            "LSG2D: oriented circles and tangency" => "lsg2d.md",
            "VGA2D: plane vectors and rotors" => "vga2d.md",
            "VGA3D: vectors and rotors" => "vga3d.md",
            "STA: special relativity" => "sta.md",
            "CSTA: conformal spacetime and twistors" => "csta.md",
        ],
        "Plotting" => "plotting.md",
        "Conversions" => "conversions.md",
        "Migrating from PGA2D.jl" => "migration.md",
        "Core API" => "api.md",
    ],
    format = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true", edit_link = "main", size_threshold = 400_000),
)

deploydocs(
    repo = "github.com/ATell-SoundTheory/CliffordGeometry.jl.git",
    devbranch = "main",
    push_preview = false,
)
