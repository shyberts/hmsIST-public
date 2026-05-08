#ifndef	 _bruker_H
#define	 _bruker_H	1
typedef	struct	bruker_s {
	
	int	D_final;
	int	D_FTmod;
	int	D_xdim;

	int	X_final;
	int	X_FTmod;
	int	X_xdim;

} bruker_t;

typedef enum    bruker_action_e { BRUKER_NOACTION, BRUKER_READONLY, BRUKER_WRITEALSO } bruker_action_t;
#endif	 /* _bruker_H */
