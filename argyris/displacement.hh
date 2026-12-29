#ifndef DISPLACEMENT_HH
#define DISPLACEMENT_HH

/** Initial out-of-plane displacements w(x,y) for the flat reference sheet.
*
*	A shape is any callable f(x,y) returning a wderivs: the value of w and its
*	first and second derivatives at (x,y). mesh::add_displacement(f) turns it
*	into Argyris DOFs. The factory functions in namespace shape build the
*	standard ones, e.g.
*		mp.add_displacement(shape::quadratic(1e-3,1e-3,1e-3));
*	To add a new shape, write a function that returns such a callable; its
*	derivatives must be exact, since they are the DOFs. */

#include <cmath>

/** The value of w and its derivatives up to second order at one point. */
struct wderivs {
	double w,wx,wy,wxx,wxy,wyy;
};

namespace shape {

/** w = c. */
inline auto constant(double c) {
	return [=](double,double) {return wderivs{c,0,0,0,0,0};};
}

/** w = a x + b y. */
inline auto linear(double a,double b) {
	return [=](double x,double y) {return wderivs{a*x+b*y,a,b,0,0,0};};
}

/** w = a x^2 + b x y + c y^2. */
inline auto quadratic(double a,double b,double c) {
	return [=](double x,double y) {
		return wderivs{a*x*x+b*x*y+c*y*y,2*a*x+b*y,b*x+2*c*y,2*a,b,2*c};
	};
}

/** w = amp exp(-k (x^2+y^2)). Nonzero on the boundary, so it is not
*	compatible with clamped BCs. */
inline auto gaussian(double amp,double k) {
	return [=](double x,double y) {
		double e=amp*std::exp(-k*(x*x+y*y));
		return wderivs{e,-2*k*x*e,-2*k*y*e,
			-2*k*(1-2*k*x*x)*e,4*k*k*x*y*e,-2*k*(1-2*k*y*y)*e};
	};
}

/** w = amp (1-x^2/Lx^2)^2 (1-y^2/Ly^2)^2, a bump on the rectangle
*	[-Lx,Lx]x[-Ly,Ly] that satisfies the clamped BCs: on x=+-Lx only w_xx is
*	nonzero, and on y=+-Ly only w_yy. */
inline auto clamped_bump(double amp,double Lx,double Ly) {
	// The 1D profile (1-x^2/L^2)^2 and its first two derivatives
	auto profile=[](double x,double L,double &f,double &fp,double &fpp) {
		double L2=L*L,u=1-x*x/L2;
		f=u*u;
		fp=-4*x*u/L2;
		fpp=(12*x*x/L2-4)/L2;
	};
	return [=](double x,double y) {
		double f,fp,fpp,g,gp,gpp;
		profile(x,Lx,f,fp,fpp);
		profile(y,Ly,g,gp,gpp);
		return wderivs{amp*f*g,amp*fp*g,amp*f*gp,amp*fpp*g,amp*fp*gp,amp*f*gpp};
	};
}

}

#endif
