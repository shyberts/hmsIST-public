#ifndef	 _args_brr2pipe_H
#define	 _args_brr2pipe_H	1

// int	arg_info(arg_t *arg, FILE *fp, exit_t do_exit);

int	arg_init(arg_t *arg);

int	arg_help(arg_t *arg, FILE *fp, exit_t do_exit);

int	arg_eval(arg_t *arg);

int	arg_log(arg_t *arg, int argc, char** argv);

int	arg_scan(arg_t *arg, int argc, char** argv);
#endif	 /* _args_brr2pipe_H */
