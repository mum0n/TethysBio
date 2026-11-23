# Segment: Visualization Tools, Plots, and GUI Dashboard
include("test_fixtures.jl")

@testset "TethysBio - Visualization and Dashboard" begin
    @testset "Visualization Tools & Plotting" begin
        model = initialize_model(n_agents = 40, grid = (15, 15), seed = 42)
        adata = [(:stage, length), (:size, safe_mean), (is_mature_male, count),
                 (is_ovigerous, count)]
        mdata = [:total_eggs_spawned, :total_recruits_settled]

        agent_df, model_df = run_simulation(model, 30; adata = adata, mdata = mdata)

        # 1. Population timeseries
        p_pop = plot_population_timeseries(agent_df; model_df = model_df)
        @test p_pop isa Figure

        # 2. Stage distribution
        p_inst = plot_stage_distribution(model)
        @test plot_stage_distribution(model) isa Figure
        @test p_inst isa Figure

        # 3. Size distribution by sex
        p_size = plot_size_by_sex(model)
        @test p_size isa Figure

        # 4. Stage allometry
        p_allo = plot_stage_allometry(model)
        @test plot_stage_allometry(model) isa Figure
        @test p_allo isa Figure

        # 5. Reproduction dynamics
        p_rep = plot_reproduction_dynamics(agent_df, model_df)
        @test p_rep isa Figure

        # 6. Spatial habitat
        p_spat = plot_spatial_habitat(model)
        @test p_spat isa Figure

        # 7. Maturity ogives
        p_mat = plot_maturity_ogives(model)
        @test p_mat isa Figure

        # 8. Executive simulation dashboard
        p_dash = plot_simulation_dashboard(model, agent_df; model_df = model_df)
        @test p_dash isa Figure

        # 9. Stock-recruitment diagnostic figure
        p_sr = plot_stock_recruitment(model, agent_df; model_df = model_df)
        @test p_sr isa Figure

        # 10. Batch export to temporary directory
        mktempdir() do tmp_dir
            exported = export_all_plots(
                model,
                agent_df,
                tmp_dir;
                model_df = model_df,
                ext = "png"
            )
            @test length(exported) == 10
            @test any(endswith(f, "abm_spatial_summary.png") for f in exported)
            for f in exported
                @test isfile(f)
                @test filesize(f) > 0
            end
        end
    end

    @testset "Agents.jl Visualization and Animation Tools" begin
        # 1. Attribute mappings
        test_juv_m = Organism(
            1, (5, 5), juvenile, male, 5, 100.0, 15.0, 1.5, 20.0, 0.0, 50.0,
            false, 0, 0.0, 0
        )
        test_juv_f = Organism(
            2, (5, 5), juvenile, female, 5, 100.0, 15.0, 1.5, 20.0, 0.0, 50.0,
            false, 0, 0.0, 0
        )
        test_ovig = Organism(
            3, (5, 5), adult, female, 10, 800.0, 75.0, 120.0, 40.0, 0.0, 150.0,
            false, 50000, 365.0, 1
        )
        test_legal = Organism(
            4, (5, 5), adult, male, 12, 1200.0, 105.0, 450.0, 60.0, 0.0, 200.0,
            false, 0, 0.0, 0
        )
        test_subleg = Organism(
            5, (5, 5), adult, male, 10, 900.0, 80.0, 180.0, 40.0, 0.0, 160.0,
            false, 0, 0.0, 0
        )
        test_larva = Organism(
            6, (5, 5), zoea, undifferentiated, 1, 10.0, 1.5, 0.01, 5.0, 0.0, 10.0,
            false, 0, 0.0, 0
        )

        @test organism_color(test_juv_m, IBMParameters()) == "#56B4E9"
        @test organism_color(test_juv_f, IBMParameters()) == "#CC79A7"
        @test organism_color(test_ovig, IBMParameters()) == "#D55E00"
        @test organism_color(test_legal, IBMParameters()) == "#003B73"
        @test organism_color(test_subleg, IBMParameters()) == "#0072B2"
        @test organism_color(test_larva, IBMParameters()) == "#E69F00"
        # The colour ramp follows the configured legal size, not a hardcoded one
        loose = IBMParameters(fishery = FisheryParams(legal_size_male = 80.0))
        @test organism_color(test_subleg, loose) == "#003B73"

        @test organism_marker(test_juv_m) === :rect
        @test organism_marker(test_juv_f) === :circle
        @test organism_marker(test_larva) === :diamond

        @test organism_size(test_larva) >= 4.0
        @test organism_size(test_legal) > organism_size(test_juv_m)

        # 2. Environmental heatarray extraction
        model_test = initialize_model(n_agents = 10, grid = (15, 15), seed = 99)
        t_mat = organism_heatarray(model_test, :temperature_field)
        @test size(t_mat) == (15, 15)
        f_mat = organism_heatarray(model_test, :food_availability_field)
        @test size(f_mat) == (15, 15)

        # 3. Spatial summary plot
        out_summary = joinpath(tempdir(), "test_abm_summary_$(rand(1000:9999)).png")
        fig = plot_abm_summary(model_test; output_path = out_summary)
        @test isfile(out_summary)
        @test filesize(out_summary) > 0
        rm(out_summary; force = true)

        # 4. Animation video generation
        out_anim = joinpath(tempdir(), "test_anim_$(rand(1000:9999)).mp4")
        anim_path = animate_organism_simulation(
            model_test;
            filepath = out_anim,
            frames = 3,
            dt = 1,
            framerate = 5
        )
        @test isfile(anim_path)
        @test filesize(anim_path) > 0
        rm(anim_path; force = true)
    end

    @testset "Dashboard scenario TOML export handles typed parameter structs" begin
        params = IBMParameters()
        cfg_structs = Dict{Symbol, Any}(
            :environment => params.environment,
            :simulation => params.simulation,
            :fishery => params.fishery,
            :toggles => params.toggles,
            :organism => params.organism,
            :species => params.species
        )
        mktempdir() do tmpdir
            toml_path = joinpath(tmpdir, "scenario_test.toml")
            exported = TethysBio.DashboardShared.export_scenario_toml(
                toml_path,
                cfg_structs;
                aoi_coords = (lon = -62.5, lat = 44.2),
                exclusion_boxes = [
                    ExclusionBox(
                        id = 1, name = "MPA-1",
                        xmin = 5.0, xmax = 12.0, ymin = 4.0, ymax = 11.0,
                        active = true
                    )
                ],
                stage_distribution = TethysBio.DashboardShared.DEFAULT_STAGE_DISTRIBUTION
            )
            @test isfile(exported)
            parsed = TOML.parsefile(exported)
            @test haskey(parsed, "environment")
            @test haskey(parsed, "simulation")
            @test haskey(parsed, "fishery")
            @test haskey(parsed, "species")
            @test parsed["aoi"]["lon"] == -62.5
            @test length(parsed["spatial_exclusion"]["boxes"]) == 1
            @test length(parsed["initial_stage_distribution"]) == 20
        end
    end

end
