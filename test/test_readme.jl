using Test

# The README's example must run as written, in a module that has loaded nothing else.
@testset "README example runs" begin
    readme = replace(read(joinpath(@__DIR__, "..", "README.md"), String), "\r\n" => "\n")
    block = match(r"## Example\n\n```julia\n(.*?)\n```"s, readme)
    @test block !== nothing
    m = Module(:ReadmeExample)
    redirect_stdout(devnull) do
        Base.include_string(m, block[1], "README.md")
    end
    info = Base.invokelatest(getglobal, m, :info)
    @test info.n_input == 3
    @test info.n_combined == 1
end
