#ifndef	 _args_PGSselect_H
#define	 _args_PGSselect_H	1

int	arg_init(arg_t *arg);

int	arg_develop(arg_t *arg, FILE *fp, exit_t do_exit, char* argv0);

int	arg_help(arg_t *arg, FILE *fp, exit_t do_exit, char* argv0);

int	arg_scan(arg_t *arg, int argc, char** argv );

int	arg_eval(arg_t *arg);

#endif	 /* _args_PGSselect_H */
