#pragma once

/*******************************************************************
*  SPATIAL GRID CONFIGURATION
*
*  Configuration of the spatial partitioning of a domain into chunks.
*  DomGridConfig defines the base domain grid.
*  WinGridConfig<AL> describes a window with additional layers.
*******************************************************************/
namespace particle_craft::core::config::spatial
{
	struct DomGridConfig {
		static constexpr int COLUMNS = 6;
		static constexpr int ROWS = 6;
	};

	template<int AdditionalLayers>
	struct WinGridConfig {
		using DomGrid = DomGridConfig;
		static constexpr int ADDITIONAL_LAYERS = AdditionalLayers;
	};

	using WinGridConfigH0 = WinGridConfig<0>;
	using WinGridConfigH1 = WinGridConfig<1>;
	using WinGridConfigH2 = WinGridConfig<2>;
}
