#pragma once


namespace gcore
{
	// Floor division (correct for negative coordinates)
	inline int floor_div(int a, int b) {
		return (a / b) - (a % b != 0 && (a ^ b) < 0);
	}

	// Floor modulo (correct for negative coordinates)
	inline int floor_mod(int a, int b) {
		return ((a % b) + b) % b;
	}
}
