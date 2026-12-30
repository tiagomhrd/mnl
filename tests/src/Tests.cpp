#include <ranges>
#include <algorithm>
#include "catch_amalgamated.hpp"

#include "mnl.hpp"
#include "pnl.hpp"
#include "gtq.hpp"
#include "glq.hpp"

using namespace mnl;

const int dim(const int d, const int k) {
	if (k == -1) return 0;
	if (k == 0) return 1;
	return std::ranges::fold_left(std::views::iota((k > d ? k : d) + 1, k + d + 1), 1LL, std::multiplies<int>()) /
		std::ranges::fold_left(std::views::iota(1, (k > d ? d : k) + 1), 1LL, std::multiplies<int>());
}

TEST_CASE("Space Dimensions") {
	SECTION("2D Monomials") {
		const int d = 2;
		for (int k = 0; k < 5; ++k)
			REQUIRE(Poly<d>::SpaceDim(k) == dim(d, k));
	}
	SECTION("3D Monomials") {
		const int d = 3;
		for (int k = 0; k < 5; ++k)
			REQUIRE(Poly<d>::SpaceDim(k) == dim(d, k));
	}
	SECTION("4D Monomials") {
		const int d = 4;
		for (int k = 0; k < 5; ++k)
			REQUIRE(Poly<d>::SpaceDim(k) == dim(d, k));
	}
	SECTION("5D Monomials") {
		const int d = 5;
		for (int k = 0; k < 5; ++k)
			REQUIRE(Poly<d>::SpaceDim(k) == dim(d, k));
	}
	SECTION("6D Monomials") {
		const int d = 6;
		for (int k = 0; k < 5; ++k)
			REQUIRE(Poly<d>::SpaceDim(k) == dim(d, k));
	}
}

TEST_CASE("Monomial Order") {
	SECTION("2D Monomials") {
		const int d = 2;
		for (monOrder k = 0; k < 5; ++k)
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
				REQUIRE(Poly<d>::MonOrder(alpha) == k);
	}
	SECTION("3D Monomials") {
		const int d = 3;
		for (monOrder k = 0; k < 5; ++k)
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
				REQUIRE(Poly<d>::MonOrder(alpha) == k);
	}
	SECTION("4D Monomials") {
		const int d = 4;
		for (monOrder k = 0; k < 5; ++k)
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
				REQUIRE(Poly<d>::MonOrder(alpha) == k);
	}
	SECTION("5D Monomials") {
		const int d = 5;
		for (monOrder k = 0; k < 5; ++k)
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
				REQUIRE(Poly<d>::MonOrder(alpha) == k);
	}
	SECTION("6D Monomials") {
		const int d = 6;
		for (monOrder k = 0; k < 5; ++k)
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
				REQUIRE(Poly<d>::MonOrder(alpha) == k);
	}
}

// Checks the first and last monomials of every order whose indices fit in an int, up to maxOrder.
template<int d>
static bool checkOrderLimits(const monOrder maxOrder) {
	long long first = 0, next = 1; // Indices of the first monomials of orders k and k + 1
	for (monOrder k = 0; k <= maxOrder && next <= 2147483647LL; ++k) {
		if (Poly<d>::SpaceDim(k) != next || Poly<d>::MonOrder((monIndex)first) != k || Poly<d>::MonOrder((monIndex)(next - 1)) != k)
			return false;
		first = next;
		next = 1;
		for (int i = 1; i <= d; ++i)
			next = next * (k + 1 + i) / i;
	}
	return true;
}

TEST_CASE("High orders") {
	REQUIRE(checkOrderLimits<1>(1000));
	REQUIRE(checkOrderLimits<2>(1000));
	REQUIRE(checkOrderLimits<3>(1000));
	REQUIRE(checkOrderLimits<4>(1000));
	REQUIRE(checkOrderLimits<6>(1000));
	REQUIRE(checkOrderLimits<9>(1000));
}

TEST_CASE("Compile time evaluation") {
	STATIC_REQUIRE(PSpace2D::MonOrder(7) == 3);
	STATIC_REQUIRE(PSpace2D::Exponent(7, 0) == 2);
	STATIC_REQUIRE(PSpace2D::Product(5, 7) == 18);
	STATIC_REQUIRE(PSpace2D::D(7, 1) == 3);
	STATIC_REQUIRE(PSpace3D::AD(0, 2) == 3);
}

TEST_CASE("Sum of Exponents = Order") {
	
	SECTION("2D Monomials") {
		const int d = 2;
		for (monOrder k = 0; k < 5; ++k) {
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
				int expSum = 0;
				for (int x = 0; x < d; ++x)
					expSum += Poly<d>::Exponent(alpha, x);
				REQUIRE(expSum == k);
			}
		}
	}
	SECTION("3D Monomials") {
		const int d = 3;
		for (monOrder k = 0; k < 5; ++k) {
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
				int expSum = 0;
				for (int x = 0; x < d; ++x)
					expSum += Poly<d>::Exponent(alpha, x);
				REQUIRE(expSum == k);
			}
		}
	}
	SECTION("4D Monomials") {
		const int d = 4;
		for (monOrder k = 0; k < 5; ++k) {
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
				int expSum = 0;
				for (int x = 0; x < d; ++x)
					expSum += Poly<d>::Exponent(alpha, x);
				REQUIRE(expSum == k);
			}
		}
	}
	SECTION("5D Monomials") {
		const int d = 5;
		for (monOrder k = 0; k < 5; ++k) {
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
				int expSum = 0;
				for (int x = 0; x < d; ++x)
					expSum += Poly<d>::Exponent(alpha, x);
				REQUIRE(expSum == k);
			}
		}
	}
	SECTION("6D Monomials") {
		const int d = 6;
		for (monOrder k = 0; k < 5; ++k) {
			for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
				int expSum = 0;
				for (int x = 0; x < d; ++x)
					expSum += Poly<d>::Exponent(alpha, x);
				REQUIRE(expSum == k);
			}
		}
	}
}

TEST_CASE("Product") {
	SECTION("2D Monomials") {
		const int d = 2;
		SECTION("Product with Zero") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(-1, alpha) == -1);
					REQUIRE(Poly<d>::Product(alpha, -1) == -1);
				}
			}
		}
		SECTION("Product with 1") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(0, alpha) == alpha);
					REQUIRE(Poly<d>::Product(alpha, 0) == alpha);
				}
			}
		}
		SECTION("Recover monomial from products of variables") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					monIndex Product = 0;
					for (int x = 0; x < d; ++x)
						for (int exp = 1; exp <= Poly<d>::Exponent(alpha, x); ++exp)
							Product = Poly<d>::Product(Product, x + 1);
					REQUIRE(Product == alpha);
				}
			}
		}
	}
	SECTION("3D Monomials") {
		const int d = 3;
		SECTION("Product with Zero") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(-1, alpha) == -1);
					REQUIRE(Poly<d>::Product(alpha, -1) == -1);
				}
			}
		}
		SECTION("Product with 1") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(0, alpha) == alpha);
					REQUIRE(Poly<d>::Product(alpha, 0) == alpha);
				}
			}
		}
		SECTION("Recover monomial from products of variables") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					monIndex Product = 0;
					for (int x = 0; x < d; ++x)
						for (int exp = 1; exp <= Poly<d>::Exponent(alpha, x); ++exp)
							Product = Poly<d>::Product(Product, x + 1);
					REQUIRE(Product == alpha);
				}
			}
		}
	}
	SECTION("4D Monomials") {
		const int d = 4;
		SECTION("Product with Zero") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(-1, alpha) == -1);
					REQUIRE(Poly<d>::Product(alpha, -1) == -1);
				}
			}
		}
		SECTION("Product with 1") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(0, alpha) == alpha);
					REQUIRE(Poly<d>::Product(alpha, 0) == alpha);
				}
			}
		}
		SECTION("Recover monomial from products of variables") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					monIndex Product = 0;
					for (int x = 0; x < d; ++x)
						for (int exp = 1; exp <= Poly<d>::Exponent(alpha, x); ++exp)
							Product = Poly<d>::Product(Product, x + 1);
					REQUIRE(Product == alpha);
				}
			}
		}
	}
	SECTION("5D Monomials") {
		const int d = 5;
		SECTION("Product with Zero") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(-1, alpha) == -1);
					REQUIRE(Poly<d>::Product(alpha, -1) == -1);
				}
			}
		}
		SECTION("Product with 1") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(0, alpha) == alpha);
					REQUIRE(Poly<d>::Product(alpha, 0) == alpha);
				}
			}
		}
		SECTION("Recover monomial from products of variables") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					monIndex Product = 0;
					for (int x = 0; x < d; ++x)
						for (int exp = 1; exp <= Poly<d>::Exponent(alpha, x); ++exp)
							Product = Poly<d>::Product(Product, x + 1);
					REQUIRE(Product == alpha);
				}
			}
		}
	}
	SECTION("6D Monomials") {
		const int d = 6;
		SECTION("Product with Zero") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(-1, alpha) == -1);
					REQUIRE(Poly<d>::Product(alpha, -1) == -1);
				}
			}
		}
		SECTION("Product with 1") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					REQUIRE(Poly<d>::Product(0, alpha) == alpha);
					REQUIRE(Poly<d>::Product(alpha, 0) == alpha);
				}
			}
		}
		SECTION("Recover monomial from products of variables") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					monIndex Product = 0;
					for (int x = 0; x < d; ++x)
						for (int exp = 1; exp <= Poly<d>::Exponent(alpha, x); ++exp)
							Product = Poly<d>::Product(Product, x + 1);
					REQUIRE(Product == alpha);
				}
			}
		}
	}
}

TEST_CASE("Derivatives and AntiDerivatives") {
	SECTION("2D Monomials") {
		const int d = 2;
		SECTION("Derivative of AntiDerivative recovers monomial") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					for (int x = 0; x < d; ++x) {
						REQUIRE(Poly<d>::D(Poly<d>::AD(alpha, x), x) == alpha);
					}
				}
			}
		}
	}
	SECTION("3D Monomials") {
		const int d = 3;
		SECTION("Derivative of AntiDerivative recovers monomial") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					for (int x = 0; x < d; ++x) {
						REQUIRE(Poly<d>::D(Poly<d>::AD(alpha, x), x) == alpha);
					}
				}
			}
		}
	}
	SECTION("4D Monomials") {
		const int d = 4;
		SECTION("Derivative of AntiDerivative recovers monomial") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					for (int x = 0; x < d; ++x) {
						REQUIRE(Poly<d>::D(Poly<d>::AD(alpha, x), x) == alpha);
					}
				}
			}
		}
	}
	SECTION("5D Monomials") {
		const int d = 5;
		SECTION("Derivative of AntiDerivative recovers monomial") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					for (int x = 0; x < d; ++x) {
						REQUIRE(Poly<d>::D(Poly<d>::AD(alpha, x), x) == alpha);
					}
				}
			}
		}
	}
	SECTION("6D Monomials") {
		const int d = 6;
		SECTION("Derivative of AntiDerivative recovers monomial") {
			for (monOrder k = 0; k < 5; ++k) {
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha) {
					for (int x = 0; x < d; ++x) {
						REQUIRE(Poly<d>::D(Poly<d>::AD(alpha, x), x) == alpha);
					}
				}
			}
		}
	}
}

TEST_CASE("Product and AntiDerivatives") {

	SECTION("2D Monomials") {
		const int d = 2;
		SECTION("AntiDerivative is product with variable") {
			for (monOrder k = 0; k < 5; ++k)
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
					for (int x = 0; x < d; ++x)
						REQUIRE(Poly<d>::AD(alpha, x) == Poly<d>::Product(alpha, x + 1));
		}
	}
	SECTION("3D Monomials") {
		const int d = 3;
		SECTION("AntiDerivative is product with variable") {
			for (monOrder k = 0; k < 5; ++k)
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
					for (int x = 0; x < d; ++x)
						REQUIRE(Poly<d>::AD(alpha, x) == Poly<d>::Product(alpha, x + 1));
		}
	}
	SECTION("4D Monomials") {
		const int d = 4;
		SECTION("AntiDerivative is product with variable") {
			for (monOrder k = 0; k < 5; ++k)
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
					for (int x = 0; x < d; ++x)
						REQUIRE(Poly<d>::AD(alpha, x) == Poly<d>::Product(alpha, x + 1));
		}
	}
	SECTION("5D Monomials") {
		const int d = 5;
		SECTION("AntiDerivative is product with variable") {
			for (monOrder k = 0; k < 5; ++k)
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
					for (int x = 0; x < d; ++x)
						REQUIRE(Poly<d>::AD(alpha, x) == Poly<d>::Product(alpha, x + 1));
		}
	}
	SECTION("6D Monomials") {
		const int d = 6;
		SECTION("AntiDerivative is product with variable") {
			for (monOrder k = 0; k < 5; ++k)
				for (monIndex alpha = dim(d, k - 1); alpha < dim(d, k); ++alpha)
					for (int x = 0; x < d; ++x)
						REQUIRE(Poly<d>::AD(alpha, x) == Poly<d>::Product(alpha, x + 1));
		}
	}
}

TEST_CASE("README Tests") {
	SECTION("mnl.hpp"){
		// Space Dimension
		REQUIRE(mnl::PSpace2D::SpaceDim(0) == 1);  // {1}
		REQUIRE(mnl::PSpace2D::SpaceDim(1) == 3);  // {1, x, y}
		REQUIRE(mnl::PSpace2D::SpaceDim(2) == 6);  // {1, x, y, x^2, xy, y^2}
		REQUIRE(mnl::PSpace2D::SpaceDim(3) == 10); // {1, x, y, x^2, xy, y^2, x^3, x^2y, xy^2, y^3}

		// Monomial Order
		REQUIRE(mnl::PSpace2D::MonOrder(0) == 0);  // m_0 = 1
		REQUIRE(mnl::PSpace2D::MonOrder(1) == 1);  // m_1 = x
		REQUIRE(mnl::PSpace2D::MonOrder(5) == 2);  // m_5 = y^2
		REQUIRE(mnl::PSpace2D::MonOrder(7) == 3);  // m_7 = x^2y

		// Exponents
		// x is direction 0, y is direction 1
		// m_0 = 1 = x^0 * y^0
		REQUIRE(mnl::PSpace2D::Exponent(0, 0) == 0);
		REQUIRE(mnl::PSpace2D::Exponent(0, 1) == 0);
		// m_1 = x = x^1 * y^0
		REQUIRE(mnl::PSpace2D::Exponent(1, 0) == 1);
		REQUIRE(mnl::PSpace2D::Exponent(1, 1) == 0);
		// m_7 = x^2y = x^2 * y^1
		REQUIRE(mnl::PSpace2D::Exponent(7, 0) == 2);
		REQUIRE(mnl::PSpace2D::Exponent(7, 1) == 1);

		// Product
		// m_5 * m_7 = y^2 * x^2y = x^2y^3 = m_18
		REQUIRE(mnl::PSpace2D::Product(5, 7) == 18);

		// Derivative
		// m_0 = 1 = x^0 * y^0
		REQUIRE(mnl::PSpace2D::D(0, 0) == -1); // d/dx(1) = 0 = m_-1
		REQUIRE(mnl::PSpace2D::D(0, 1) == -1); // d/dy(1) = 0 = m_-1

		// m_1 = x = x^1 * y^0
		REQUIRE(mnl::PSpace2D::D(1, 0) == 0);  // d/dx(x) = 1 = m_0
		REQUIRE(mnl::PSpace2D::D(1, 1) == -1); // d/dy(x) = 0 = m_-1

		// m_7 = x^2y = x^2 * y^1
		REQUIRE(mnl::PSpace2D::D(7, 0) == 4);  // d/dx(x^2y) ~ xy = m_4
		REQUIRE(mnl::PSpace2D::D(7, 1) == 3);  // d/dy(x^2y) ~ x^2 = m_3

		// Antiderivative
		// m_0 = 1 = x^0 * y^0
		REQUIRE(mnl::PSpace2D::AD(0, 0) == 1); // ADx(1) = x = m_1
		REQUIRE(mnl::PSpace2D::AD(0, 1) == 2); // ADy(1) = y = m_2

		// m_1 = x = x^1 * y^0
		REQUIRE(mnl::PSpace2D::AD(1, 0) == 3);  // ADx(x) ~ x^2 = m_3
		REQUIRE(mnl::PSpace2D::AD(1, 1) == 4);  // ADy(x) ~ xy  = m_4

		// m_7 = x^2y = x^2 * y^1
		REQUIRE(mnl::PSpace2D::AD(7, 0) == 11);  // ADx(x^2y) ~ x^3y   = m_11
		REQUIRE(mnl::PSpace2D::AD(7, 1) == 12);  // ADy(x^2y) ~ x^2y^2 = m_12
	}
	SECTION("pnl.hpp"){
		mnl::pnl2D p, q;
		// p is x^2 + y^2
		p.Terms[3] = 1.0;
		p.Terms[5] = 1.0;
		// q is 2 * x^3 + 3 * y^3
		q.Terms[6] = 2.0;
		q.Terms[9] = 3.0;

		mnl::pnl2D prod = p * q;
		// prod = 2 * x^5 + 3 * x^2y^3 + 2 * x^3y^2 + 3 * y^5
		REQUIRE(prod.Terms[15] == 2.0); // 2 * x^5     = 2 * m_15
		REQUIRE(prod.Terms[18] == 3.0); // 3 * x^2y^3  = 3 * m_18
		REQUIRE(prod.Terms[17] == 2.0); // 2 * x^3y^2  = 2 * m_17
		REQUIRE(prod.Terms[20] == 3.0); // 3 * y^5     = 3 * m_20

		// p^2 = x^4 + 2 * x^2y^2 + y^4
		p *= p;
		REQUIRE(p.Terms[10] == 1.0); // 1 * x^4     = 1 * m_10
		REQUIRE(p.Terms[12] == 2.0); // 2 * x^2y^2  = 2 * m_12
		REQUIRE(p.Terms[14] == 1.0); // 1 * y^4     = 1 * m_14

		// p^2 + q = x^4 + 2 * x^2y^2 + y^4 + 2 * x^3 + 3 * y^3
		p += q;
		REQUIRE(p.Terms[10] == 1.0); // 1 * x^4     = 1 * m_10
		REQUIRE(p.Terms[12] == 2.0); // 2 * x^2y^2  = 2 * m_12
		REQUIRE(p.Terms[14] == 1.0); // 1 * y^4     = 1 * m_14
		REQUIRE(p.Terms[6]  == 2.0); // 2 * x^3     = 2 * m_6
		REQUIRE(p.Terms[9]  == 3.0); // 3 * y^3     = 3 * m_9
	}
}

TEST_CASE("2D Polynomials") {
	const int d = 2;
	SECTION("(x+y)^2") {
		pnl2D p1;
		p1.Terms[1] = 1.;
		p1.Terms[2] = 1.;
		p1 *= p1;
		REQUIRE(p1.Terms[3] == 1.0);
		REQUIRE(p1.Terms[4] == 2.0);
		REQUIRE(p1.Terms[5] == 1.0);
		REQUIRE(p1.Terms.size() == 3);
		REQUIRE(p1.Order() == 2);
	}
	SECTION("(x+y)^3") {
		pnl2D p1, res;
		p1.Terms[1] = 1.;
		p1.Terms[2] = 1.;
		res = p1 * p1 * p1;
		
		REQUIRE(res.Terms[6] == 1.0);
		REQUIRE(res.Terms[7] == 3.0);
		REQUIRE(res.Terms[8] == 3.0);
		REQUIRE(res.Terms[9] == 1.0);
		REQUIRE(res.Terms.size() == 4);
		REQUIRE(res.Order() == 3);
	}
	SECTION("(x+1)^2") {
		pnl2D p1;
		p1.Terms[1] = 1.;
		p1.Terms[0] = 1.;
		p1 *= p1;
		REQUIRE(p1.Terms[3] == 1.0);
		REQUIRE(p1.Terms[1] == 2.0);
		REQUIRE(p1.Terms[0] == 1.0);
		REQUIRE(p1.Terms.size() == 3);
		REQUIRE(p1.Order() == 2);
	}
	SECTION("(x+1)(x-1)") {
		pnl2D p1, p2;
		p1.Terms[1] = 1.;
		p1.Terms[0] = 1.;
		p2.Terms[1] = 1.;
		p2.Terms[0] = -1.;
		p1 *= p2;
		REQUIRE(p1.Terms[3] == 1.0);
		REQUIRE(p1.Terms[0] == -1.0);
		REQUIRE(p1.Terms.size() == 2);
		REQUIRE(p1.Order() == 2);
	}
}

TEST_CASE("Polynomials with fractional coefficients") {
	SECTION("Terms below 1 are kept") {
		pnl2D p, q;
		p.Terms[1] = 0.5;
		q.Terms[2] = -0.25;
		p += q;
		REQUIRE(p.Terms.size() == 2);
		REQUIRE(p.Terms[1] == 0.5);
		REQUIRE(p.Terms[2] == -0.25);
		const pnl2D prod = q * q;
		REQUIRE(prod.Terms.size() == 1);
		REQUIRE(prod.Terms.at(5) == 0.0625);
	}
	SECTION("Terms that cancel are removed") {
		pnl2D p, q;
		p.Terms[1] = 0.5;
		q.Terms[1] = -0.5;
		p += q;
		REQUIRE(p.Terms.empty());
	}
}

TEST_CASE("3D Polynomials") {
	const int d = 3;
	SECTION("(x+y)^2") {
		pnl3D p1;
		p1.Terms[1] = 1.;
		p1.Terms[2] = 1.;
		p1 *= p1;
		REQUIRE(p1.Terms[4] == 1.0);
		REQUIRE(p1.Terms[5] == 2.0);
		REQUIRE(p1.Terms[7] == 1.0);
		REQUIRE(p1.Terms.size() == 3);
		REQUIRE(p1.Order() == 2);
	}
	SECTION("(x+y+z)^2") {
		pnl3D p1;
		p1.Terms[1] = 1.;
		p1.Terms[2] = 1.;
		p1.Terms[3] = 1.;
		p1 *= p1;
		REQUIRE(p1.Terms[4] == 1.0);
		REQUIRE(p1.Terms[7] == 1.0);
		REQUIRE(p1.Terms[9] == 1.0);
		REQUIRE(p1.Terms[5] == 2.0);
		REQUIRE(p1.Terms[6] == 2.0);
		REQUIRE(p1.Terms[8] == 2.0);
		REQUIRE(p1.Terms.size() == 6);
		REQUIRE(p1.Order() == 2);
	}
	SECTION("(x+y+z)^3") {
		pnl3D p1, res;
		p1.Terms[1] = 1.;
		p1.Terms[2] = 1.;
		p1.Terms[3] = 1.;
		res = p1 * p1 * p1;

		REQUIRE(res.Terms[10] == 1.0);
		REQUIRE(res.Terms[16] == 1.0);
		REQUIRE(res.Terms[19] == 1.0);
		REQUIRE(res.Terms[11] == 3.0);
		REQUIRE(res.Terms[12] == 3.0);
		REQUIRE(res.Terms[13] == 3.0);
		REQUIRE(res.Terms[14] == 6.0);
		REQUIRE(res.Terms[15] == 3.0);
		REQUIRE(res.Terms[17] == 3.0);
		REQUIRE(res.Terms[18] == 3.0);
		REQUIRE(res.Terms.size() == 10);
		REQUIRE(res.Order() == 3);
	}
}

// Largest error over the integrals of x^p, p = 0, ..., k, on [-1,1] or [0,1].
static double maxMomentError(const std::vector<std::array<double, 2>>& quadrature, const int k, const bool unitInterval) {
	double maxError = 0.0;
	for (int p = 0; p <= k; ++p) {
		double integral = 0.0;
		for (const auto& qData : quadrature)
			integral += qData[1] * std::pow(qData[0], p);
		const double exact = unitInterval ? 1. / (p + 1.) : (p % 2 ? 0. : 2. / (p + 1.));
		maxError = std::max(maxError, std::abs(integral - exact));
	}
	return maxError;
}

TEST_CASE("Line Quadrature") {
	SECTION("Gauss-Legendre") {
		constexpr double tol = 1e-14;
		for (mnl::monOrder k = 0; k <= 61; ++k) {
			INFO("k = " << k);
			REQUIRE(maxMomentError(mnl::GaussLegendre(k), k, false) < tol);
			REQUIRE(maxMomentError(mnl::GaussLegendreR(k), k, true) < tol);
		}
		for (int n = 1; n <= 31; ++n) {
			INFO("n = " << n);
			REQUIRE(mnl::GaussLegendreN(n).size() == (size_t)n);
			REQUIRE(maxMomentError(mnl::GaussLegendreN(n), 2 * n - 1, false) < tol);
			REQUIRE(maxMomentError(mnl::GaussLegendreRN(n), 2 * n - 1, true) < tol);
		}
	}
	SECTION("Gauss-Lobatto") {
		constexpr double tol = 1e-14;
		for (mnl::monOrder k = 0; k <= 63; ++k) {
			INFO("k = " << k);
			REQUIRE(maxMomentError(mnl::GaussLobatto(k), k, false) < tol);
			REQUIRE(maxMomentError(mnl::GaussLobattoR(k), k, true) < tol);
		}
		for (int n = 2; n <= 33; ++n) {
			INFO("n = " << n);
			REQUIRE(mnl::GaussLobattoN(n).size() == (size_t)n);
			REQUIRE(maxMomentError(mnl::GaussLobattoN(n), 2 * n - 3, false) < tol);
			REQUIRE(maxMomentError(mnl::GaussLobattoRN(n), 2 * n - 3, true) < tol);
		}
	}
}

TEST_CASE("Triangle Quadrature") {
	SECTION("Size of quadrature"){
		for (mnl::monOrder k = 0; k <= 14; ++k)
			REQUIRE(mnl::GaussLegendreTriangle(k).size() == mnl::_nQuadraturePointsPerOrder[(size_t)k]);
	}
	SECTION("Integration of x^n"){
		constexpr std::array<std::array<double, 2>, 3> triangle {
			std::array<double, 2>{0.,0.},
			std::array<double, 2>{1.,0.},
			std::array<double, 2>{0.,1.}
		};
		constexpr double area = 0.5;
		constexpr double tol = 1e-13;
		for (mnl::monOrder k = 0; k <= 14; ++k){
			INFO("k = " << k);
			const double res = 1./(double((k + 1)*(k + 2)));
			const auto quadrature = mnl::GaussLegendreTriangle(k);
			double integral = 0.0;
			for (const auto& qData : quadrature){
				const double &w = qData[2];
				const double &xi0 = qData[0], 
							 &xi1 = qData[1], 
							  xi2 = 1. - xi0 - xi1;
				const double xg = xi0 * triangle[0][0] + xi1 * triangle[1][0] + xi2 * triangle[2][0];
				integral += pow(xg, k) * w;
			}
			integral *= area;
			REQUIRE_THAT(integral, Catch::Matchers::WithinAbs(res, tol));
		}
	}
	SECTION("Every monomial to double precision"){
		// The average of xi0^a * xi1^b over the triangle is 2 * a! * b! / (a + b + 2)!
		for (mnl::monOrder k = 0; k <= 14; ++k){
			const auto quadrature = mnl::GaussLegendreTriangle(k);
			for (int a = 0; a <= k; ++a){
				for (int b = 0; a + b <= k; ++b){
					INFO("k = " << k << ", a = " << a << ", b = " << b);
					double average = 0.0;
					for (const auto& qData : quadrature)
						average += std::pow(qData[0], a) * std::pow(qData[1], b) * qData[2];
					const double exact = 2. * (double)mnl::Factorial(a) * (double)mnl::Factorial(b) / (double)mnl::Factorial(a + b + 2);
					REQUIRE(std::abs(average / exact - 1.) < 5e-15);
				}
			}
		}
	}
}

TEST_CASE("Unavailable quadratures throw") {
	for (const int k : { -1, 62 }) {
		REQUIRE_THROWS_AS(mnl::GaussLegendre(k), std::out_of_range);
		REQUIRE_THROWS_AS(mnl::GaussLegendreR(k), std::out_of_range);
	}
	for (const int n : { 0, 32 }) {
		REQUIRE_THROWS_AS(mnl::GaussLegendreN(n), std::out_of_range);
		REQUIRE_THROWS_AS(mnl::GaussLegendreRN(n), std::out_of_range);
	}
	for (const int k : { -1, 64 }) {
		REQUIRE_THROWS_AS(mnl::GaussLobatto(k), std::out_of_range);
		REQUIRE_THROWS_AS(mnl::GaussLobattoR(k), std::out_of_range);
	}
	for (const int n : { 1, 34 }) {
		REQUIRE_THROWS_AS(mnl::GaussLobattoN(n), std::out_of_range);
		REQUIRE_THROWS_AS(mnl::GaussLobattoRN(n), std::out_of_range);
	}
	for (const int k : { -1, 15 })
		REQUIRE_THROWS_AS(mnl::GaussLegendreTriangle(k), std::out_of_range);
	// Limits of the tables are still available.
	REQUIRE(mnl::GaussLegendre(61).size() == 31);
	REQUIRE(mnl::GaussLobatto(63).size() == 33);
	REQUIRE(mnl::GaussLegendreTriangle(14).size() == 42);
}

int main(int argc, char* argv[]) {
	int result = Catch::Session().run(argc, argv);
	return result;
}