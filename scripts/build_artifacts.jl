# Build lazy Julia Artifact tarballs from `resources/data/` and update `Artifacts.toml`.
#
# Usage:
#   julia scripts/build_artifacts.jl [--tag data-v1] [--out /tmp/eegfun_artifacts] [--only data_bdf,...]
#
# After running, upload the generated `.tar.gz` files to the GitHub Release for `--tag`:
#   gh release create data-v1 /tmp/eegfun_artifacts/*.tar.gz --latest=false \
#     --title "Example & Test Data (v1)" --notes "Lazy Julia Artifacts for EegFun.jl."

using SHA
using Tar
using TOML

const REPO_ROOT = dirname(@__DIR__)
const GITHUB_REPO = "igmmgi/EegFun.jl"

# Maps artifact name => relative folder inside `resources/`
const DEFAULT_ARTIFACTS = [
    "data_bdf" => "data/bdf",
    "data_brainvision" => "data/brainvision",
    "data_edf" => "data/edf",
    "data_eeglab" => "data/eeglab",
    "data_fieldtrip" => "data/fieldtrip",
    "data_fif" => "data/fif",
    "data_julia_erps" => "data/julia/erps",
    "data_julia_tf" => "data/julia/tf",
    "data_xdf" => "data/xdf",
]

function _parse_args(args)
    tag = "data-v1"
    out_dir = "/tmp/eegfun_artifacts"
    only = Set{String}()
    i = 1
    while i <= length(args)
        if args[i] == "--tag" && i < length(args)
            tag = args[i+1]
            i += 2
        elseif args[i] == "--out" && i < length(args)
            out_dir = args[i+1]
            i += 2
        elseif args[i] == "--only" && i < length(args)
            for name in split(args[i+1], ','; keepempty = false)
                push!(only, strip(name))
            end
            i += 2
        else
            error("Unknown argument: $(args[i])")
        end
    end
    return tag, out_dir, only
end

function _discover_artifacts(only::Set{String})
    entries = copy(DEFAULT_ARTIFACTS)
    known = Set(first.(entries))
    for name in sort!(collect(only))
        name in known && continue
        startswith(name, "data_") || error("Artifact name must start with 'data_': $name")
        rel = replace(name, "_" => "/"; count = 1)
        push!(entries, name => rel)
    end
    isempty(only) && return entries
    return [p for p in entries if p.first in only]
end

function _copy_normalized(src_dir::String, dst_dir::String)
    mkpath(dst_dir)
    for (root, _, files) in walkdir(src_dir)
        rel_root = relpath(root, src_dir)
        target_root = rel_root == "." ? dst_dir : joinpath(dst_dir, rel_root)
        mkpath(target_root)
        for f in files
            startswith(f, ".") && continue
            src_f = joinpath(root, f)
            dst_f = joinpath(target_root, f)
            cp(src_f, dst_f; force = true)
            chmod(dst_f, 0o644)
        end
    end
end

function _build_tarball(name::String, src_dir::String, out_dir::String)
    isdir(src_dir) || error("Source directory not found: $src_dir")
    targz_path = joinpath(out_dir, "$(name).tar.gz")

    tree_hash = mktempdir() do tmp
        stage_dir = joinpath(tmp, "stage")
        _copy_normalized(src_dir, stage_dir)

        tar_path = joinpath(tmp, "$(name).tar")
        Tar.create(stage_dir, tar_path)
        th = open(Tar.tree_hash, tar_path)

        # Compress deterministically with gzip
        open(targz_path, "w") do io
            run(pipeline(`gzip -9 -n -c $tar_path`, stdout = io))
        end

        # Verify round-trip tree hash after decompression
        rt_th = open(`gzip -dc $targz_path`) do io
            Tar.tree_hash(io)
        end
        th == rt_th || error("Round-trip tree hash mismatch for $name: $th != $rt_th")
        return th
    end

    tarball_sha256 = open(io -> bytes2hex(sha256(io)), targz_path)
    return targz_path, tree_hash, tarball_sha256
end

function main()
    tag, out_dir, only = _parse_args(ARGS)
    mkpath(out_dir)

    artifacts_toml = joinpath(REPO_ROOT, "Artifacts.toml")
    toml_data = isfile(artifacts_toml) ? TOML.parsefile(artifacts_toml) : Dict{String,Any}()

    entries = _discover_artifacts(only)
    println("Building $(length(entries)) artifact(s) for release tag '$tag' -> $out_dir")

    total_bytes = 0
    for (name, rel_dir) in entries
        src_dir = joinpath(REPO_ROOT, "resources", rel_dir)
        targz_path, tree_hash, tarball_sha256 = _build_tarball(name, src_dir, out_dir)
        sz = filesize(targz_path)
        total_bytes += sz
        url = "https://github.com/$(GITHUB_REPO)/releases/download/$(tag)/$(name).tar.gz"

        toml_data[name] = Dict{String,Any}(
            "git-tree-sha1" => tree_hash,
            "lazy" => true,
            "download" => [Dict{String,Any}("url" => url, "sha256" => tarball_sha256)],
        )
        println("  $(rpad(name, 18)) $(lpad(round(sz / 1048576; digits = 2), 6)) MB  tree=$(tree_hash[1:12])…")
    end

    # Write Artifacts.toml with deterministic key order
    open(artifacts_toml, "w") do io
        for name in sort!(collect(keys(toml_data)))
            TOML.print(io, Dict(name => toml_data[name]); sorted = true)
            println(io)
        end
    end

    println("\nTotal compressed size: $(round(total_bytes / 1048576; digits = 2)) MB")
    println("Updated: $artifacts_toml")
    println("\nUpload command:")
    println("  gh release create $tag $(out_dir)/*.tar.gz --latest=false \\")
    println("    --title \"Example & Test Data ($tag)\" \\")
    println("    --notes \"Lazy Julia Artifacts for EegFun.jl example and test datasets.\"")
end

main()
