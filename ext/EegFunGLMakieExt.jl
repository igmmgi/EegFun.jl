# GLMakie.jl backend extension for interactive EEG figure windows.
module EegFunGLMakieExt

using EegFun
using GLMakie

######################################
######### Internal Functions #########
######################################

function __init__()
    EegFun.MAKIE_EXT_STATE.glmakie_active = true
    EegFun.MAKIE_EXT_STATE.create_screen = (; size = nothing) -> begin
        return isnothing(size) ? GLMakie.Screen() : GLMakie.Screen(size = size)
    end
    EegFun.MAKIE_EXT_STATE.display_screen =
        (fig; size = nothing) -> begin
            screen = isnothing(size) ? GLMakie.Screen() : GLMakie.Screen(size = size)
            display(screen, fig)
            return screen
        end
    EegFun.MAKIE_EXT_STATE.set_title =
        (title::String; screen = nothing) -> begin
            try
                GLMakie.activate!(title = title)
            catch
            end
            if !isnothing(screen) && hasproperty(screen, :glscreen)
                try
                    gl = screen.glscreen
                    !isnothing(gl) && GLMakie.GLFW.SetWindowTitle(gl, title)
                catch
                end
            end
        end
end

end # module
