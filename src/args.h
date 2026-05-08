#ifndef	 _args_H
#define	 _args_H	1
#include <stdio.h>

typedef enum		{ NONE_hmsFILE_enum, PHF, PADDED, DIRECT, PADDED_DIRECT } hmsFILE_enum;
typedef enum    	{ NONE_IST_enum, D, S } IST_enum;

typedef	struct	arg_s {

	char	ISTtype[1024];
	IST_enum	IST;

	char	in_name[1024];
	char	out_name[1024];
	char	file_name[1024];
	char	fileformat[1024];
	hmsFILE_enum	hmsFILE;
	int	dim;
	int	X_final;

	int	Y_final;
	int	Z_final;
	int	T_final;
	int	U_final;
	int	XYZ_auto;
	int	override_bounds;
	int	ref;
	int	auto_ref;

	int	method;
	int	intZF;
	double	def;
	double	X_correct;
	double	Y_correct;
	double	Z_correct;
	double	T_correct;
	double	X_p0;
	double	Y_p0;
	double	Z_p0;
	double	T_p0;
	double	X_p1;
	double	Y_p1;
	double	Z_p1;
	double	T_p1;

 	char	xp_name[1024];
	char	yp_name[1024];
 	char	zp_name[1024];
 	char	tp_name[1024];

	int	NUA;
	int	swap_phases;
	int	alt_neg;
	int	ve;

	int	start_zero;
	int	override_incr;
	double	i_mult;
	double	e_mult;
	int	itr;
	int	xExt;
	int	yExt;
	int	zExt;
	int	tExt;

	int	fft_partial;
	double	fixX;
	double	fixY;
	double	fixZ;
	double	fixT;
	int	fix_width;

	int	verb;
	double	mult;
	double	mult_default;
	int	user;
	char    residual_name[1024];
	char    l2_residual_name[1024];
	int	mlock;
	int	debug;
	char    log_name[1024];
	int	help;
	int	develop;
	int	info;

	int	modify;
	int	noToBePicked;
	int	seed;

	double	deconvJ;
	double	deconvDw;
	double	deconvSw;
	double	deconvLvl;
	char    prof_name[1024];

	int	order;

	char    sampling[1024];
	int	worst;
	int	PGS1only;
	int	PGS2only;
	int	list;

	int	n;
	void*	*p;
} arg_t;

typedef enum    exit_e { NO_EXIT, EXIT_ON_HELP, EXIT_ON_INFO } exit_t;

typedef enum	fix_e { NO_FIX = -999111 } fix_t;

void	arg_default(arg_t *arg);
int	arg_info(arg_t *arg, FILE *fp, exit_t do_exit);
void	arg_log(arg_t *arg, int argc, char** argv);
#endif	 /* _args_H */
