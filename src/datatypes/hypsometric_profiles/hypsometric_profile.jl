using DataFrames

"""
A HypsometricProfile represents the variation in elevation from the coastline to inland areas. It can be constructed manually or by using `load_hsps_nc()` and a NetCDF-file.
"""
@kwdef mutable struct HypsometricProfile{DT <: Real}
	width::DT
	width_unit::String
	elevation::Vector{DT}
	elevation_unit::String
	cumulativeArea::Vector{DT}
	area_unit::String
	cumulativeExposure::Matrix{DT}
	exposureNames::Vector{String}
	exposureUnits::Vector{String}
	doLog::Bool
	distance::Vector{DT} = DT[]
	slope::Vector{DT} = DT[]

	function HypsometricProfile(coast_length::DT, coast_length_unit::String,
		elevations::Array{DT}, elevation_unit::String, area::Array{DT}, area_unit::String,
		exposure_data::Array{DT, 2}, exposure_names::Array{String}, exposure_units::Array{String}) where {DT <: Real}

		private_validate_hspf_args(elevations, area, exposure_data, exposure_names, exposure_units)

		new{DT}(coast_length, coast_length_unit, elevations, elevation_unit, cumsum(area), area_unit, cumsum(exposure_data, dims = 1), exposure_names, exposure_units,
			false, DT[], DT[])
	end

	# Constructor without exposure names
	function HypsometricProfile(coast_length::DT, coast_length_unit::String,
		elevations::Array{DT}, elevation_unit::String, area::Array{DT}, area_unit::String,
		exposure_data::Array{DT, 2}, exposure_units::Array{String}) where {DT <: Real}

		# Create default exposure names based on the number of exposure units
		exposure_names = ["exposure_$i" for i in 1:size(exposure_data, 2)]

		return HypsometricProfile(coast_length, coast_length_unit, elevations, elevation_unit, area, area_unit,
			exposure_data, exposure_names, exposure_units)
	end

	function HypsometricProfile(df::DataFrame; exposureCols = Symbol[], exposureUnits = String[], units = (width = "m", elevation = "m", area = "m²"))

		exposure_data = isempty(exposureCols) ? zeros(Float32, nrow(df), 0) : Matrix{Float32}(df[!, exposureCols])
		exposure_names = String.(exposureCols)

		private_validate_hspf_args(df.elevation, df.cumulativeArea, exposure_data, exposure_names, exposureUnits)

		new{Float32}(df.width[1], units.width,
			df.elevation, units.elevation,
			df.cumulativeArea, units.area,
			exposure_data, exposure_names, exposureUnits,
			false, Float32[], Float32[])
	end

end

function private_validate_hspf_args(elevations, area, exposure_data, exposure_names, exposure_units)

	n_elevations = length(elevations)
	n_area = length(area)
	n_exposure_data = size(exposure_data, 1)
	n_exposure_cols = size(exposure_data, 2)

	problems = String[]

	if (n_elevations != n_area)
		push!(problems, "HypsometricProfile elevations and area must have the same length, but got $(n_elevations) elevation and $(n_area) area values.")
	end

	if (n_exposure_data > 0 && (n_elevations != n_exposure_data))
		push!(problems, "HypsometricProfile exposure_data must have one row per elevation, but got $(n_elevations) elevations and $(n_exposure_data) exposure_data rows.")
	end

	if (length(exposure_names) != n_exposure_cols)
		push!(problems, "HypsometricProfile needs one exposure name per exposure_data column, but got $(length(exposure_names)) names and $(n_exposure_cols) columns.")
	end

	if (length(exposure_units) != n_exposure_cols)
		push!(problems, "HypsometricProfile needs one exposure unit per exposure_data column, but got $(length(exposure_units)) units and $(n_exposure_cols) columns.")
	end

	if (n_elevations < 2)
		push!(problems, "HypsometricProfile requires at least two elevation values, but got $(n_elevations).")
	end

	if (!issorted(elevations))
		i = findfirst(i -> elevations[i] < elevations[i-1], 2:n_elevations) + 1
		push!(problems, "HypsometricProfile elevations must be sorted in ascending order, but elevations[$i] = $(elevations[i]) < elevations[$(i-1)] = $(elevations[i-1]).")
	end

	if (!allunique(exposure_names))
		duplicates = unique(filter(x -> count(==(x), exposure_names) > 1, exposure_names))
		push!(problems, "HypsometricProfile exposure names must be unique. Duplicates found: $(duplicates).")
	end

	if (!isempty(area) && area[1] != 0)
		push!(problems, "HypsometricProfile area must start with zero, but got area[1] = $(area[1]).")
	end

	if !isempty(problems)
		throw(ArgumentError("Invalid arguments for HypsometricProfile:\n- " * join(problems, "\n- ")))
	end

	return true

end

"""
   distance(hspf::HypsometricProfile, e::Real)
  
Compute the distance of elevation e (given in m) from the coastline in hspf. disatnce is returned in km.
"""
function distance(hspf::HypsometricProfile{DT}, e::Real)::DT where {DT <: Real}
	return private_distance(hspf.elevation, hspf.cumulativeArea, hspf.width, e)
end

function private_distance(elevation::Vector{DT}, cumulativeArea::Vector{DT}, width::DT, e::Real)::DT where {DT <: Real}

	inv_w = inv(width) # Inverse of width to avoid repeated division and do multiplication instead - performance
	d = zero(DT) # Initialize the distance to zero - using zero(DT) to ensure the type is correct (type stability)

	@inbounds if (e <= first(elevation))
		return d
	end

	ind::Int64 = searchsortedfirst(elevation, e) # Find the index of the first element in elevation that is greater than or equal to e

	# Calculate distances for all full segments before the index of e and cumulate them
	@inbounds for i in 2:(ind-1)

		Δ_area = cumulativeArea[i] - cumulativeArea[i-1] # Calculate the change in area between the current and previous index
		Δ_e = (elevation[i] - elevation[i-1]) * 1e-3 # Calculate the change in elevation between the current and previous index, converting to km
		hyopthenuse = Δ_area * inv_w # Calculate the hypotenuse of the triangle formed by the change in area and width
		Δ_distance = hyopthenuse * hyopthenuse - Δ_e * Δ_e # Applying the Pythagorean theorem to calculate the change in distance from the coastline, given the change in area and elevation
		if Δ_distance > 0
			d += sqrt(Δ_distance) # If the calculated change in distance is positive, add it to the total distance
		end

	end

	# For the last segment, calculate the distance from the last elevation point to e
	if ind <= length(elevation)

		@inbounds begin
			Δ_e = (elevation[ind] - elevation[ind-1]) * 1e-3 # Calculate the change in elevation in the last segment, converting to km
			Δ_e_partial = (e - elevation[ind-1]) * 1e-3  # Partial segment height from elevation[ind-1] up to e, in km
			Δ_area = (cumulativeArea[ind] - cumulativeArea[ind-1]) * (Δ_e_partial / Δ_e) # Calculate the change in area for the last segment, scaled by the relative change in elevation
			hyp = Δ_area * inv_w
			Δ_distance = hyp*hyp - Δ_e_partial * Δ_e_partial
			if Δ_distance > 0
				d += sqrt(Δ_distance) # If the calculated change in distance is positive, add it to the total distance
			end
		end
	end
	return d

end

function private_distances(elevation::Vector{DT}, cumulativeArea::Vector{DT}, width::DT) where {DT <: Real}

	n = length(elevation) # Length of the elevation vector
	cum_dist = Vector{DT}(undef, n) # Initialize a vector to store cumulative distances, with the same length as the elevation vector

	cum_dist[1] = zero(DT) # Distance at the first elevation point is zero
	inv_w = inv(width) # Inverse the width to avoid repeated division and do multiplication instead - performance

	@inbounds for i in 2:n
		Δ_area = cumulativeArea[i] - cumulativeArea[i-1] # Calculate the change in area between the current and previous index
		Δ_e = (elevation[i] - elevation[i-1]) * 1e-3  # Calculate the change in elevation between the current and previous index, converting to km
		hyopthenuse = Δ_area * inv_w # Calculate the hypotenuse of the triangle formed by the change in area and width
		Δ_distance = hyopthenuse * hyopthenuse - Δ_e * Δ_e # Applying the Pythagorean theorem to calculate the change in distance from the coastline, given the change in area and elevation
		segment_distance = Δ_distance > 0 ? sqrt(Δ_distance) : zero(DT) # If the calculated change in distance is positive, use it; otherwise, set it to zero
		cum_dist[i] = cum_dist[i-1] + segment_distance # Cumulatively add the segment distance to the total distance
	end

	return cum_dist
end

function distance!(hspf::HypsometricProfile{DT}) where {DT <: Real}
	hspf.distance = private_distances(hspf.elevation, hspf.cumulativeArea, hspf.width)
	return hspf.distance
end

# Important: returned unit is km/km (or m/m ...)
function slope(hspf::HypsometricProfile{DT}, i::Int) where {DT <: Real}
	return private_slope(hspf.elevation, hspf.cumulativeArea, hspf.width, i)
end

# Slope function to pre-calculate slopes for not-yet existing HypsometricProfiles
function private_slope(elevation::Vector{DT}, cumulativeArea::Vector{DT}, width::DT, i::Int) where {DT <: Real}
	i <= 1 && return Inf
	n = length(elevation)
	if (i > n)
		# Take the last two points to calculate the slope, as we are beyond the last point
		return (width / (cumulativeArea[n] - cumulativeArea[n-1])) * (elevation[n] - elevation[n-1]) * convert(DT, 0.001)
	else
		# Take the points at index i and i-1 to calculate the slope
		return (width / (cumulativeArea[i] - cumulativeArea[i-1])) * (elevation[i] - elevation[i-1]) * convert(DT, 0.001)
	end
end

function private_slopes(elevation::Vector{DT}, cumulativeArea::Vector{DT}, width::DT) where {DT <: Real}
	n = length(elevation) # Length of the elevation vector
	slopes = Vector{DT}(undef, n) # Initialize a vector to store slopes, with the same length as the elevation vector

	slopes[1] = Inf # Slope at the first elevation point is infinite (or undefined)

	@inbounds for i in 2:n
		slopes[i] = (width / (cumulativeArea[i] - cumulativeArea[i-1])) * (elevation[i] - elevation[i-1]) * convert(DT, 0.001) # Calculate the slope for each segment
	end

	return slopes
end

function slope!(hspf::HypsometricProfile{DT}) where {DT <: Real}
	hspf.slope = private_slopes(hspf.elevation, hspf.cumulativeArea, hspf.width)
	return hspf.slope
end

function private_recalc_dist!(hspf::HypsometricProfile{DT}) where {DT <: Real}
	if !isempty(hspf.distance)
		# Overwrite the actual values not just create a new pointer to a new array, 
		# as the slope vector is already allocated and used in other places, so we need to keep the same reference
		new = private_distances(hspf.elevation, hspf.cumulativeArea, hspf.width)
		resize!(hspf.distance, length(new))
		copyto!(hspf.distance, new)
	end
end

function private_recalc_slope!(hspf::HypsometricProfile{DT}) where {DT <: Real}
	if !isempty(hspf.slope)
		# Overwrite the actual values not just create a new pointer to a new array, 
		# as the slope vector is already allocated and used in other places, so we need to keep the same reference
		new = private_slopes(hspf.elevation, hspf.cumulativeArea, hspf.width)
		resize!(hspf.slope, length(new))
		copyto!(hspf.slope, new)
	end
end

function precompute!(hspf::HypsometricProfile{DT}) where {DT <: Real}
	distance!(hspf)
	slope!(hspf)
end

function resample!(hspf::HypsometricProfile{DT}, elevation::Array{DT}) where {DT <: Real}
	if (hspf.elevation != elevation)
		el = copy(elevation)

		if (hspf.elevation[1] < el[1])
			pushfirst!(el, hspf.elevation[1])
		end

		can = Array{DT}(undef, size(el, 1))
		cden::Array{DT, 2} = Array{DT, 2}(undef, size(el, 1), size(hspf.cumulativeExposure, 2))

		for i in 1:size(el, 1)
			t_exposure = exposure(hspf, el[i])
			can[i] = t_exposure[1]
			cden[i, :] = t_exposure[2]
		end

		hspf.elevation = el
		hspf.cumulativeArea = can
		hspf.cumulativeExposure = cden

		# If distance and slope are already calculated, recalculate them
		private_recalc_dist!(hspf)
		private_recalc_slope!(hspf)
	end
end


"""
	compress!(hspf::HypsometricProfile)
  
Comress a hypsometric profile by removing colinear points. Calculations on compressed hypsometric profiles can be faster. Idempotent operation.
"""
function compress!(hspf::HypsometricProfile{DT}) where {DT <: Real}
	if (size(hspf.elevation, 1) > 2)
		i = 2
		d = 0
		keep = ones(Bool, size(hspf.elevation, 1))
		nzlf = false

		while i < size(hspf.elevation, 1) && !nzlf
			if (complete_zero(exposure(hspf, hspf.elevation[i-1])) && complete_zero(exposure(hspf, hspf.elevation[i])))
				keep[i-1] = false
				d = d + 1
			else
				nzlf = true
			end
			i += 1
		end

		for j in i:(size(hspf.elevation, 1)-1)
			if private_colinear_lines(hspf, j - 1, j, j + 1, !nzlf)
				keep[j] = false
				d = d + 1
			end
		end

		# OLD:
		#newElevation = zeros(DT, size(hspf.elevation, 1) - d)
		#newCumulativeArea = zeros(DT, size(hspf.elevation, 1) - d)
		newCumulativeExposure = zeros(DT, size(hspf.cumulativeExposure, 1) - d, size(hspf.cumulativeExposure, 2))

		c = 1
		for i in 1:size(hspf.elevation, 1)
			if (keep[i])
				hspf.elevation[c] = hspf.elevation[i]
				hspf.cumulativeArea[c] = hspf.cumulativeArea[i]
				newCumulativeExposure[c, :] = hspf.cumulativeExposure[i, :]
				c += 1
			end
		end

		resize!(hspf.elevation, c - 1)
		resize!(hspf.cumulativeArea, c - 1)
		hspf.cumulativeExposure = newCumulativeExposure

		# Check if distance, and slope are already calculated, if so, recalculate them
		private_recalc_dist!(hspf)
		private_recalc_slope!(hspf)
	end
end

function compress_multithread!(hspf::HypsometricProfile{DT}, mtlock) where {DT <: Real}
	if (size(hspf.elevation, 1) > 2)
		i = 2
		d = 0
		keep = ones(Bool, size(hspf.elevation, 1))
		nzlf = false

		while i < size(hspf.elevation, 1) && !nzlf
			if (complete_zero(exposure(hspf, hspf.elevation[i-1])) && complete_zero(exposure(hspf, hspf.elevation[i])))
				keep[i-1] = false
				d = d + 1
			else
				nzlf = true
			end
			i += 1
		end

		for j in i:(size(hspf.elevation, 1)-1)
			if private_colinear_lines(hspf, j - 1, j, j + 1, !nzlf)
				keep[j] = false
				d = d + 1
			end
		end

		# OLD:
		#newElevation = zeros(DT, size(hspf.elevation, 1) - d)
		#newCumulativeArea = zeros(DT, size(hspf.elevation, 1) - d)
		newCumulativeExposure = zeros(DT, size(hspf.cumulativeExposure, 1) - d, size(hspf.cumulativeExposure, 2))

		c = 1
		for i in 1:size(hspf.elevation, 1)
			if (keep[i])
				Threads.lock(mtlock) do
					hspf.elevation[c] = hspf.elevation[i]
					hspf.cumulativeArea[c] = hspf.cumulativeArea[i]
				end
				newCumulativeExposure[c, :] = hspf.cumulativeExposure[i, :]
				c += 1
			end
		end


		Threads.lock(mtlock) do
			resize!(hspf.elevation, c - 1)
			resize!(hspf.cumulativeArea, c - 1)
			hspf.cumulativeExposure = newCumulativeExposure
			private_recalc_dist!(hspf)
			private_recalc_slope!(hspf)
		end
	end
end

function get_position(hspf::HypsometricProfile, s::String)
	if (s == "area")
		return 0
	end
	if (findfirst(==(s), hspf.exposureNames) != nothing)
		return findfirst(==(s), hspf.exposureNames)
	end
	return -1
end

get_position(hspf::HypsometricProfile, n::Symbol) = get_position(hspf, String(n))

"""
	unit(hspf::HypsometricProfile, s::Symbol)  
	unit(hspf::HypsometricProfile, s::String)    

	returns the unit (of type String) of the exposure variable with name s (where s can be a string or a symbol)
"""
function unit(hspf::HypsometricProfile, s::String)
	p = get_position(hspf, s)
	if (p == 0)
		return hspf.area_unit
	end
	if (p > 0)
		return hspf.exposureUnits[p]
	end
	return "unknown symbol: $s"
end

unit(hspf::HypsometricProfile, n::Symbol) = unit(hspf, String(n))

function complete_zero(exposure::Tuple{DT, Vector{DT}}) where {DT <: Real}
	if (exposure[1] != 0)
		return false
	end
	if length(exposure) == 1
		return true
	else
		for i in 1:size(exposure[2], 1)
			if exposure[2][i] != 0
				return false
			end
		end
		return true
	end
end

function complete_zero(exposure::Array{DT}) where {DT <: Real}
	for i in 1:size(exposure, 1)
		if exposure[i] != 0
			return false
		end
	end
	return true
end

function private_colinear_lines(hspf::HypsometricProfile, i1::Int64, i2::Int64, i3::Int64, check_zero::Bool)::Bool
	ex1 = exposure(hspf, hspf.elevation[i1])
	ex2 = exposure(hspf, hspf.elevation[i2])
	ex3 = exposure(hspf, hspf.elevation[i3])
	r = (hspf.elevation[i2] - hspf.elevation[i1]) / (hspf.elevation[i3] - hspf.elevation[i1])
	# hack to capture special case that makes problems (if e3 is very small)
	if (check_zero && complete_zero(ex2) && !complete_zero(ex3))
		return false
	end
	return isapprox(ex2[1], ex1[1] + r * (ex3[1] - ex1[1])) && isapprox(ex2[2], ex1[2] + r * (ex3[2] - ex1[2]))
end
