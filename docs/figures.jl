# Figures of the documentation, computed with the package at build time and saved as SVG in src/assets/figures, in a
# light and a dark variant: the stylesheet assets/figures.css shows the one of the theme of the reader.
using FinancialToolbox, ForwardDiff, Plots
using Plots.Colors: RGB, HSL
# GR draws without a display on the CI runner
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
gr()

const FIGURES = mkpath(joinpath(@__DIR__, "src", "assets", "figures"))

# The palette of the figures, in the order of its use: blue, teal, amber; `quiet` for the marks that are context. The diverging
# pair is blue below zero and amber above. The light variants are darker steps of the same hues.
const THEMES = (light = (series = ["#2563d9", "#0a8a6f", "#b86e0b"], quiet = "#a7adb8", ring = "#ffffff", text = "#1f2328", muted = "#5b6470", axis = "#b9b4ab", grid = "#e6e3de", floor = "#f3f1ec", mesh = ["#dfe5f0", "#8fa9d6"], diverging = ["#2563d9", "#f1efeb", "#c47a12"], ramp = ["#9db8ec", "#2563d9", "#12306b"]), dark = (series = ["#4f8cff", "#00d4aa", "#ffb84d"], quiet = "#5a6684", ring = "#0b1020", text = "#f5f7fa", muted = "#a0aec0", axis = "#3a4466", grid = "#252d47", floor = "#151b2e", mesh = ["#1b2442", "#3d5596"], diverging = ["#4f8cff", "#1d2540", "#ffb84d"], ramp = ["#c3d6ff", "#4f8cff", "#2b4a8c"]))
# The second encoding of the series, for a reader who does not see the colours
const MARKERS = [:circle, :rect, :utriangle]

# 760 points wide, the column of the text: on a phone a figure scrolls inside its frame instead of getting too small to read (site.css)
function base_plot(theme; kwargs...)
    return plot(; size = (760, 430), background_color = :transparent, foreground_color_text = theme.muted, foreground_color_guide = theme.muted, foreground_color_axis = theme.axis, foreground_color_border = theme.axis, foreground_color_legend = nothing, legend_background_color = :transparent, legendfontcolor = theme.text, titlefontcolor = theme.text, gridcolor = theme.grid, gridalpha = 1, gridlinewidth = 1, framestyle = :axes, fontfamily = "sans-serif", titlefontsize = 11, guidefontsize = 10, tickfontsize = 9, legendfontsize = 10, titlelocation = :left, left_margin = 3Plots.mm, bottom_margin = 3Plots.mm, kwargs...)
end

function save_themes(draw, name)
    for (theme_name, theme) in pairs(THEMES)
        savefig(draw(theme), joinpath(FIGURES, "$name-$theme_name.svg"))
    end
end

# The @example blocks of a page, run in a module of their own up to the one that defines `last_name`, so that a figure
# shows the data of the page without a copy of its code. The bindings are newer than this function: they are read in
# the latest world.
function page_module(page_name, block_name, last_name)
    page = read(joinpath(@__DIR__, "src", page_name), String)
    # not the name of the block alone: a page may give it to a variable, and a module has its own name as a constant
    example = Module(Symbol(block_name, :_page))
    for block in eachmatch(Regex("```@example $block_name\\r?\\n(.*?)```", "s"), page)
        Base.include_string(example, block.captures[1])
        Base.invokelatest(isdefined, example, last_name) && break
    end
    return example
end
"The variables `names` of a page, as a named tuple."
from_page(page, names...) = Base.invokelatest(() -> NamedTuple{names}(map(name -> getfield(page, name), names)))

# The picture of the home page, an SVG written by hand: the implied volatilities of the @example block of index.md, a line for each maturity.
using Printf, TOML
hex_rgb(h) = (parse(Int, h[2:3]; base = 16), parse(Int, h[4:5]; base = 16), parse(Int, h[6:7]; base = 16))
rgb_hex(c) = "#" * join(string(round(Int, clamp(x, 0, 255)); base = 16, pad = 2) for x in c)
mix(a, b, w) = rgb_hex(muladd.(w, hex_rgb(b) .- hex_rgb(a), hex_rgb(a)))


function hero_svg(theme, (; K, T, volatilities))
    W, H, left, right, top, bottom = 960, 720, 84, 800, 44, 640
    low, high = 0.14, 0.34
    X(k) = muladd(right - left, (k - first(K)) / (last(K) - first(K)), left)
    Y(s) = muladd(bottom - top, (high - s) / (high - low), top)
    label(x, y, s; anchor = "middle", colour = theme.muted) = @sprintf("<text x=\"%.1f\" y=\"%.1f\" fill=\"%s\" font-size=\"21\" text-anchor=\"%s\">%s</text>", x, y, colour, anchor, s)
    io = IOBuffer()
    print(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" viewBox="0 0 $W $H" font-family="system-ui, -apple-system, Segoe UI, Roboto, sans-serif">""")
    for s = 0.15:0.05:0.30
        print(io, "<line x1=\"$left\" y1=\"$(Y(s))\" x2=\"$right\" y2=\"$(Y(s))\" stroke=\"$(theme.grid)\"/>", label(left - 12, Y(s) + 7, "$(round(Int, 100s))%"; anchor = "end"))
    end
    foreach(k -> print(io, label(X(k), bottom + 36, string(k))), 70:10:130)
    print(io, label((left + right) / 2, bottom + 70, "strike, for a spot of 100"), label(left - 54, top - 16, "implied volatility"; anchor = "start"))
    names = ["1 month", "3 months", "6 months", "1 year", "2 years", "4 years"]
    # the shortest maturity stands out: dark on light, light on dark
    near, middle, far = theme.ring == "#ffffff" ? theme.ramp : reverse(theme.ramp)
    for j = length(T):-1:1
        w = (j - 1) / (length(T) - 1)
        colour = w < 0.5 ? mix(far, middle, 2w) : mix(middle, near, 2w - 1)
        points = join((@sprintf("%.1f,%.1f", X(k), Y(s)) for (k, s) in zip(K, view(volatilities, :, j))), " ")
        print(io, "<polyline points=\"$points\" fill=\"none\" stroke=\"$(theme.ring)\" stroke-width=\"8\" stroke-opacity=\"0.7\" stroke-linejoin=\"round\"/><polyline points=\"$points\" fill=\"none\" stroke=\"$colour\" stroke-width=\"4\" stroke-linejoin=\"round\"/>")
        print(io, label(right + 14, Y(volatilities[end, j]) + 7, names[j]; anchor = "start", colour = theme.text))
    end
    print(io, "</svg>")
    return String(take!(io))
end

let page = from_page(page_module("index.md", "home", :volatilities), :K, :T, :volatilities)
    for (name, theme) in pairs(THEMES)
        write(joinpath(FIGURES, "hero-$name.svg"), hero_svg(theme, page))
    end
end

# ---------- The fractal of the home page ----------

# Where Newton's method for the implied volatility goes from each point of a rectangle of the complex plane. The colour
# is the root that it reaches (blue is the real one), light where it arrives in few steps and dark where it needs many.
# The number of steps has a fractional part, from the size of the last correction, so that the colour has no bands.
using Base64, JpegTurbo
const FRACTAL_WINDOW = (range(2.2, 3.3, length = 1400), range(2.505, 2.065, length = 561))
const FRACTAL_RAMPS = (
    light = (real_root = ["#f2f6ff", "#bcd0fa", "#6f9bf0", "#2c5fd0", "#14327c", "#0a1a45"], others = (["#e9fbf5", "#8fdcc8", "#22a98a", "#0b6350", "#052c24"], ["#fff6e2", "#f6cf87", "#e0962a", "#93590c", "#402503"], ["#fdeef4", "#f0b0ca", "#cd5686", "#832048", "#3a0b1f"]), none = "#f1efea"),
    dark = (real_root = ["#e4edff", "#9dbdff", "#5a8dfb", "#2a55b5", "#15295c", "#0b142e"], others = (["#dcfff6", "#7beed6", "#10c09b", "#07695a", "#062824"], ["#fff3db", "#ffd28a", "#ec9f34", "#8a5510", "#2a1a0c"], ["#ffe7f0", "#ffa8c7", "#df5f92", "#782a4f", "#25101f"]), none = "#0e1529"),
)

"The root that Newton's method reaches from `σ` (0 for none, 1 for the real one, 2 to 4 for the others) and the number of steps."
function newton_steps(σ, S0, K, T, V)
    for n = 1:80
        Δ = (V - FinancialToolbox.blprice_impl(S0, K, T, σ, true)) / FinancialToolbox.blvega_impl(S0, K, T, σ)
        abs(Δ) < 1e8 || return 0, 0.0
        σ += Δ
        e = abs(Δ) / abs(σ)
        if e < 1e-5
            root = abs(σ - 0.2) < 1e-3 ? 1 : 2 + mod(round(Int, 4 * abs(σ)) + (imag(σ) < 0), 3)
            # the correction is squared at each step: how far past 1e-5 the last one went is the fraction of a step
            return root, n - clamp(log2(log(max(e, 1e-300)) / log(1e-5)), 0, 1)
        end
    end
    return 0, 0.0
end

function newton_picture((xs, ys))
    S0, K, T = 100.0, 120.0, 1.0
    V = blsprice(S0, K, 0.0, T, 0.2, 0.0)
    at(x, y) = newton_steps(complex(x, y), S0, K, T, V)
    points = Matrix{Tuple{Int, Float64}}(undef, length(ys), length(xs))
    Threads.@threads for j in eachindex(xs)
        for i in eachindex(ys)
            points[i, j] = at(xs[j], ys[i])
        end
    end
    # on the boundaries a pixel is the mean of 5 points
    pixels = [[p] for p in points]
    Threads.@threads for j in 2:(length(xs)-1)
        for i in 2:(length(ys)-1)
            all(==(points[i, j][1]), (points[i-1, j][1], points[i+1, j][1], points[i, j-1][1], points[i, j+1][1])) && continue
            append!(pixels[i, j], at(muladd(a, step(xs), xs[j]), muladd(b, step(ys), ys[i])) for a in (-0.3, 0.3), b in (-0.3, 0.3))
        end
    end
    return pixels
end

function ramp_colour(stops, w)
    x = clamp(w, 0, 1) * (length(stops) - 1)
    i = min(floor(Int, x), length(stops) - 2)
    return muladd.(x - i, stops[i+2] .- stops[i+1], stops[i+1])
end

let pixels = newton_picture(FRACTAL_WINDOW), fewest = log(3.5), most = log(40.0)
    for (name, ramps) in pairs(FRACTAL_RAMPS)
        stops = map(ramp -> hex_rgb.(ramp), (ramps.real_root, ramps.others...))
        colour((root, n)) = root == 0 ? Float64.(hex_rgb(ramps.none)) : ramp_colour(stops[root], (log(n) - fewest) / (most - fewest))
        picture = map(pixels) do points
            mean = reduce((a, b) -> a .+ b, colour(p) for p in points) ./ length(points)
            return RGB((clamp.(mean, 0, 255) ./ 255)...)
        end
        # a JPEG inside an SVG: the stylesheet of all the packages chooses between -light.svg and -dark.svg
        height, width = size(picture)
        write(joinpath(FIGURES, "fractal-home-$name.svg"), """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" viewBox="0 0 $width $height"><image width="$width" height="$height" href="data:image/jpeg;base64,$(base64encode(jpeg_encode(picture; quality = 86)))"/></svg>""")
    end
end

# ---------- The figures of the results ----------

# the market of these figures
const K, r, T, σ, d = 100.0, 0.02, 1.0, 0.2, 0.01

# Price and Greeks of a call and a put as functions of the spot, one panel each. Gamma and vega do not depend on the
# type of the option: one curve.
function greeks_figure(theme)
    spots = collect(range(50.0, 150.0, length = 201))
    marked = 1:25:length(spots)
    panels = ["Price" => blsprice, "Delta" => blsdelta, "Gamma" => blsgamma, "Vega" => blsvega]
    plots = map(enumerate(panels)) do (i, (name, f))
        p = base_plot(theme; title = name, xlabel = i > 2 ? "spot" : "", legend = i == 1 ? :top : false, left_margin = 2Plots.mm, bottom_margin = 2Plots.mm)
        options = name in ("Gamma", "Vega") ? ["call and put" => true] : ["call" => true, "put" => false]
        for (j, (label, iscall)) in enumerate(options)
            values = f.(spots, K, r, T, σ, d, iscall)
            plot!(p, spots, values; label = nothing, color = theme.series[j], linewidth = 2)
            scatter!(p, spots[marked], values[marked]; label = label, color = theme.series[j], marker = MARKERS[j], markersize = 5, markerstrokecolor = theme.ring, markerstrokewidth = 1)
        end
        return p
    end
    return plot(plots...; layout = (2, 2), size = (820, 560), plot_title = "European options, K = 100, r = 2%, d = 1%, T = 1, σ = 20%", plot_titlefontsize = 12, plot_titlefontcolor = theme.text, background_color = :transparent)
end

# Accuracy of blsimpv in Float64: the distance from the implied volatility of the same Float64 price computed in
# BigFloat, in units of eps(Float64), for out of the money options across moneyness and volatilities. Prices that
# underflow (deep out of the money, low volatility) have no implied volatility and are left out.
const ACCURACY_MARKERS = [:circle, :rect, :utriangle, :diamond, :dtriangle]
# the volatility grows from the light to the dark end of the ramp
RAMP_ACCURACY(theme, j) = j < 3 ? mix(theme.ramp[1], theme.ramp[2], (j - 1) / 2) : mix(theme.ramp[2], theme.ramp[3], (j - 3) / 2)
function accuracy_figure(theme)
    setprecision(BigFloat, 256) do
        S0 = 100.0
        x = range(-4.0, 4.0, length = 161)
        p = base_plot(theme; title = "Error of blsimpv for options out of the money, one year", xlabel = "log(spot / strike)", ylabel = "relative error, in units of eps(Float64)", legend = :outerright, size = (820, 420), ylims = (0, 4))
        for (j, vol) in enumerate((0.05, 0.2, 0.5, 1.0, 2.0))
            xs, errors = Float64[], Float64[]
            for xi in x
                strike = S0 * exp(-xi)
                iscall = xi < 0
                price = blsprice(S0, strike, 0.0, 1.0, vol, 0.0, iscall)
                price > floatmin(Float64) || continue
                σ_float = blsimpv(S0, strike, 0.0, 1.0, price, 0.0, iscall)
                σ_big = blsimpv(big(S0), big(strike), big(0.0), big(1.0), big(price), big(0.0), iscall)
                push!(xs, xi)
                push!(errors, Float64(abs(σ_float - σ_big) / σ_big) / eps(Float64))
            end
            scatter!(p, xs, errors; label = "σ = $vol", color = RAMP_ACCURACY(theme, j), marker = ACCURACY_MARKERS[j], markersize = 4, markerstrokewidth = 0)
        end
        return p
    end
end

# Newton basins of the complex implied volatility. For complex inputs blsimpv solves f(σ) = V with Newton's method in
# the complex plane, σ ← σ + (V - f(σ)) / ν(σ), started from the implied volatility of the real parts. Started instead
# from every σ₀ of the plane, the same iteration converges to one of the infinitely many complex roots: each point is
# coloured by its root (blue for the real implied volatility, 0.2), darker the more iterations it takes; points that
# do not converge in 100 iterations are left neutral. f is the undiscounted price (r = d = 0) of FinancialToolbox,
# without the domain checks of blsprice, which reject Re σ ≤ 0.
function newton_root(σ, S0, K, T, V)
    for n = 1:100
        Δ = (V - FinancialToolbox.blprice_impl(S0, K, T, σ, true)) / FinancialToolbox.blvega_impl(S0, K, T, σ)
        isfinite(Δ) || return σ, 0
        σ += Δ
        abs(Δ) <= 1e-12 * abs(σ) && return σ, n
    end
    return σ, 0
end

function newton_basins(xs, ys)
    S0, K, T, σ_real = 100.0, 120.0, 1.0, 0.2
    V = blsprice(S0, K, 0.0, T, σ_real, 0.0)
    return [newton_root(complex(x, y), S0, K, T, V) for y in ys, x in xs]
end

const BASIN_OVERVIEW = (range(-6.0, 6.0, length = 700), range(-6.0, 6.0, length = 700))
const BASIN_ZOOM = (range(1.5, 3.5, length = 700), range(1.5, 3.5, length = 700))
const BASINS = (newton_basins(BASIN_OVERVIEW...), newton_basins(BASIN_ZOOM...))

function basin_colour(theme, (σ, n))
    neutral = parse(RGB, theme.grid)
    (n == 0 || !isfinite(abs(σ))) && return neutral
    hue = abs(σ - 0.2) < 1e-6 ? 213.0 : mod(137.5 * round(Int, 4 * abs(σ)) + 30 * sign(imag(σ)), 360)
    return convert(RGB, HSL(hue, 0.7, clamp(0.68 - 0.03 * n, 0.12, 0.68)))
end

function fractal_figure(theme)
    panels = map(zip((BASIN_OVERVIEW, BASIN_ZOOM), BASINS, ("Starting points in [-6, 6]²", "Zoom on [1.5, 3.5]²"))) do ((xs, ys), basins, title)
        p = base_plot(theme; title = title, xlabel = "Re σ₀", ylabel = "Im σ₀", aspect_ratio = :equal, xlims = extrema(xs), ylims = extrema(ys), left_margin = 2Plots.mm, bottom_margin = 2Plots.mm)
        plot!(p, xs, ys, basin_colour.(Ref(theme), basins); yflip = false)
        return p
    end
    rectangle = Shape([1.5, 3.5, 3.5, 1.5], [1.5, 1.5, 3.5, 3.5])
    plot!(panels[1], rectangle; fillalpha = 0, linecolor = theme.text, linewidth = 1.5, label = nothing)
    return plot(panels...; layout = (1, 2), size = (820, 430), plot_title = "Newton basins of the complex implied volatility, S0 = 100, K = 120, T = 1, σ = 0.2", plot_titlefontsize = 12, plot_titlefontcolor = theme.text, background_color = :transparent)
end

# Derivatives of the implied volatility of a call with respect to each input, from ForwardDiff through blsimpv, against
# the strike. The price is the one of σ = 20%, so σ itself does not move. One panel per input, each with its own scale.
function implied_volatility_derivatives_figure(theme)
    S0 = 100.0
    strikes = collect(range(80.0, 200.0, length = 121))
    gradients = map(strikes) do strike
        V = blsprice(S0, strike, r, T, σ, d)
        ForwardDiff.gradient(y -> blsimpv(y...), [S0, strike, r, T, V, d])
    end
    panels = ["∂σ/∂S0" => 1, "∂σ/∂K" => 2, "∂σ/∂V" => 5, "∂σ/∂T" => 4, "∂σ/∂r" => 3, "∂σ/∂d" => 6]
    plots = map(enumerate(panels)) do (j, (name, i))
        values = getindex.(gradients, i)
        p = base_plot(theme; title = name, xlabel = j > 3 ? "strike" : "", legend = false, xlims = extrema(strikes), left_margin = 3Plots.mm, bottom_margin = 2Plots.mm)
        plot!(p, strikes, values; color = theme.series[1], linewidth = 2.5)
        return p
    end
    return plot(plots...; layout = (2, 3), size = (820, 500), plot_title = "Derivatives of the implied volatility of a call, S0 = 100, σ = 20%, T = 1", plot_titlefontsize = 12, plot_titlefontcolor = theme.text, background_color = :transparent)
end

# Barrier options against the spot: the knock-out, the knock-in and the European option (their sum) for a down barrier
# (call) and an up barrier (put), and the deltas from ForwardDiff through the generic code. The knock-outs vanish on the
# barrier, the knock-ins become the European option there.
function barrier_figure(theme)
    panels = (("Down barrier H = 90, call", range(90.0, 150.0, length = 181), 90.0, true, blsdownout, blsdownin), ("Up barrier H = 110, put", range(50.0, 110.0, length = 181), 110.0, false, blsupout, blsupin))
    marked(spots) = 1:20:length(spots)
    plots = []
    for (title, spots, H, iscall, knock_out, knock_in) in panels
        spots = collect(spots)[2:(end-1)] # strictly on the alive side
        curves = ["knock-out" => s -> knock_out(s, K, r, T, σ, d, H, iscall), "knock-in" => s -> knock_in(s, K, r, T, σ, d, H, iscall), "European" => s -> blsprice(s, K, r, T, σ, d, iscall)]
        for (row, transform) in enumerate((f -> f, f -> (s -> ForwardDiff.derivative(f, s))))
            p = base_plot(theme; title = row == 1 ? title : "Delta", xlabel = row == 2 ? "spot" : "", legend = row == 1 ? (iscall ? :topleft : :topright) : false, left_margin = 2Plots.mm, bottom_margin = 2Plots.mm)
            vline!(p, [H]; color = theme.muted, linestyle = :dash, label = nothing)
            lo, hi = Inf, -Inf
            for (j, (label, f)) in enumerate(curves)
                values = transform(f).(spots)
                lo, hi = min(lo, minimum(values)), max(hi, maximum(values))
                plot!(p, spots, values; label = nothing, color = theme.series[j], linewidth = 2)
                scatter!(p, spots[marked(spots)], values[marked(spots)]; label = label, color = theme.series[j], marker = MARKERS[j], markersize = 5, markerstrokecolor = theme.ring, markerstrokewidth = 1)
            end
            # the vertical line of the barrier would stretch the vertical axis
            pad = (hi - lo) / 20
            ylims!(p, lo - pad, hi + pad)
            push!(plots, p)
        end
    end
    # columns: down, up; rows: price, delta
    return plot(plots[1], plots[3], plots[2], plots[4]; layout = (2, 2), size = (820, 560), plot_title = "Barrier options, K = 100, r = 2%, d = 1%, T = 1, σ = 20%", plot_titlefontsize = 12, plot_titlefontcolor = theme.text, background_color = :transparent)
end

save_themes(greeks_figure, "greeks")
save_themes(barrier_figure, "barriers")
save_themes(accuracy_figure, "accuracy")
save_themes(fractal_figure, "fractal")
save_themes(implied_volatility_derivatives_figure, "impv_derivatives")

# ---------- Times ----------

const MEASURED = TOML.parsefile(joinpath(@__DIR__, "src", "assets", "measurements.toml"))
note(text) = HTML("<p class=\"fc-machine\">$text</p>")
time_text(t) = t < 1e-6 ? @sprintf("%.0f ns", 1e9t) : t < 1e-3 ? @sprintf("%.3g μs", 1e6t) : @sprintf("%.3g ms", 1e3t)

"Horizontal bars with their value at the end: no axis, a colour for each bar."
function bars(theme, names, values; title, colors, text_of = time_text, kwargs...)
    n = length(names)
    p = base_plot(theme; title, legend = false, grid = false, xticks = false, xaxis = false, yticks = (1:n, names), yflip = true, ylims = (0.4, n + 0.6), xlims = (0, 1.35 * maximum(values)), tickfontsize = 10, kwargs...)
    bar!(p, 1:n, values; orientation = :horizontal, bar_width = 0.5, color = colors, linewidth = 0)
    for (i, x) in enumerate(values)
        annotate!(p, muladd(0.02, maximum(values), x), i, text(text_of(x), 10, theme.text, :left))
    end
    return p
end

function gpu_note()
    (; cpu, gpu, measured) = (; (Symbol(k) => v for (k, v) in MEASURED["gpu"])...)
    return note("Measured in $measured on a laptop: $cpu, and $gpu, a small card.")
end
save_themes("gpu") do theme
    data = MEASURED["gpu"]
    panels = map(enumerate(data["cases"])) do (i, title)
        bars(theme, ["CPU", "GPU"], 1e-3 .* [data["cpu_ms"][i], data["gpu_ms"][i]]; title, colors = [theme.quiet, theme.series[1]])
    end
    plot(panels...; layout = (2, 2), size = (820, 300), background_color = :transparent)
end

# Timed on the machine that builds the documentation, and every gradient is compared with that of ForwardDiff
using BenchmarkTools, Enzyme, Mooncake, Zygote
timed_note() = note("Shortest time of each, measured when this site was built, on one thread ($(strip(Sys.cpu_info()[1].model)), Julia $VERSION). The first call, which compiles the code, is not in it.")

function gradient_times(f, args)
    x = collect(args)
    on_vector(x) = f(x...)
    config = ForwardDiff.GradientConfig(on_vector, x, ForwardDiff.Chunk{6}())
    cache = Mooncake.prepare_gradient_cache(f, args...)
    runs = (() -> ForwardDiff.gradient(on_vector, x, config), () -> Enzyme.autodiff(Enzyme.Reverse, Const(f), Active, Active.(args)...), () -> Mooncake.value_and_gradient!!(cache, f, args...), () -> Zygote.gradient(f, args...))
    vectors = (identity, y -> collect(y[1]), y -> collect(y[2][2:end]), collect)
    reference = ForwardDiff.gradient(on_vector, x)
    for (run, to_vector) in zip(runs, vectors)
        isapprox(to_vector(run()), reference; rtol = 1e-8) || error("a gradient of $f differs from that of ForwardDiff")
    end
    return [@belapsed($f($(args)...)); [@belapsed($run()) for run in runs]]
end
let option = (100.0, 100.0, 0.02, 1.2, 0.2, 0.01), quoted = (100.0, 100.0, 0.02, 1.2, blsprice(option...), 0.01)
    times = (gradient_times(blsprice, option), gradient_times(blsimpv, quoted))
    save_themes("gradient") do theme
        panels = map(enumerate(("Price", "Implied volatility"))) do (i, title)
            bars(theme, ["the value", "ForwardDiff", "Enzyme", "Mooncake", "Zygote"], times[i]; title, colors = [theme.quiet; fill(theme.series[1], 4)])
        end
        plot(panels...; layout = (1, 2), size = (820, 260), background_color = :transparent, left_margin = 5Plots.mm)
    end
end

# F and Vararg{Any, N}: Julia does not specialize on a function argument or on varargs that are only passed along
in_a_loop!(out, f::F, args::Vararg{Any, N}) where {F, N} = (out .= Broadcast.broadcasted(Broadcast.combine_styles(args...), f, args...))
in_a_broadcast!(out, f::F, args::Vararg{Any, N}) where {F, N} = (out .= f.(args...))
let n = 1000
    times = map(((blsprice, Float64), (blsprice, Float32), (blsimpv, Float64), (blsimpv, Float32))) do (f, U)
        K, σ = U.(collect(range(70, 140, length = n))), U.(collect(range(0.1, 0.5, length = n)))
        S0, r, T, d = U(100), U(0.02), U(1.2), U(0.01)
        args = f === blsprice ? (S0, K, r, T, σ, d) : (S0, K, r, T, blsprice.(S0, K, r, T, σ, d), d)
        out = similar(K)
        ("$f, $U", [@belapsed(in_a_loop!($out, $f, $(args)...)), @belapsed(in_a_broadcast!($out, $f, $(args)...))] ./ n)
    end
    save_themes("broadcast") do theme
        panels = [bars(theme, ["loop", "broadcast"], values; title, colors = [theme.quiet, theme.series[1]]) for (title, values) in times]
        plot(panels...; layout = (2, 2), size = (820, 300), background_color = :transparent, left_margin = 3Plots.mm)
    end
end
