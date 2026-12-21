#include "CCD_Override.h"
#include "Ligand_Utility.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdint.h>
#include <cctype>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <vector>
#include <unistd.h>
#include <sys/stat.h>

//---- builtin fingerprint (injected by the Makefile; safe fallbacks keep the file compilable on its own) ----//
#ifndef CCD_BUILTIN_DATE
#define CCD_BUILTIN_DATE "unknown"
#endif
#ifndef CCD_BUILTIN_MD5
#define CCD_BUILTIN_MD5 "unknown"
#endif
#ifndef CCD_BUILTIN_ENTRIES
#define CCD_BUILTIN_ENTRIES 0
#endif

//---- configuration ----//
string CCD_TSV_PATH="";
int CCD_WARN_MODE=0;

//---- loaded table ----//
static map <string,string> g_tsv_pdbx;    // key -> pdbx type
static map <string,string> g_tsv_cameo;   // key -> CAMEO class (I/O/P/N/X)
static map <string,int>    g_tsv_index;   // key -> synthetic index
static bool   g_loaded=false;
static string g_path="";
static string g_md5="";
static int    g_rows=0;

//---- coverage bookkeeping (--ccd-warn) ----//
static set <string> g_het_groups;
static set <string> g_unknown_ids;
static set <string> g_warned_ids;

//-----------------------------------------------------------------------------------------------------------//
//---- minimal MD5 (RFC 1321) => stable content fingerprint without external dependencies ----//
namespace
{
struct MD5_CTX
{
	uint32_t h[4];
	unsigned char buf[64];
	uint64_t total_bits;
	size_t n;
	MD5_CTX()
	{
		h[0]=0x67452301u; h[1]=0xefcdab89u; h[2]=0x98badcfeu; h[3]=0x10325476u;
		total_bits=0; n=0;
	}
	static uint32_t rol(uint32_t x,int c){return (x<<c)|(x>>(32-c));}
	void block(const unsigned char *p)
	{
		static const uint32_t K[64]=
		{
			0xd76aa478u,0xe8c7b756u,0x242070dbu,0xc1bdceeeu,
			0xf57c0fafu,0x4787c62au,0xa8304613u,0xfd469501u,
			0x698098d8u,0x8b44f7afu,0xffff5bb1u,0x895cd7beu,
			0x6b901122u,0xfd987193u,0xa679438eu,0x49b40821u,
			0xf61e2562u,0xc040b340u,0x265e5a51u,0xe9b6c7aau,
			0xd62f105du,0x02441453u,0xd8a1e681u,0xe7d3fbc8u,
			0x21e1cde6u,0xc33707d6u,0xf4d50d87u,0x455a14edu,
			0xa9e3e905u,0xfcefa3f8u,0x676f02d9u,0x8d2a4c8au,
			0xfffa3942u,0x8771f681u,0x6d9d6122u,0xfde5380cu,
			0xa4beea44u,0x4bdecfa9u,0xf6bb4b60u,0xbebfbc70u,
			0x289b7ec6u,0xeaa127fau,0xd4ef3085u,0x04881d05u,
			0xd9d4d039u,0xe6db99e5u,0x1fa27cf8u,0xc4ac5665u,
			0xf4292244u,0x432aff97u,0xab9423a7u,0xfc93a039u,
			0x655b59c3u,0x8f0ccc92u,0xffeff47du,0x85845dd1u,
			0x6fa87e4fu,0xfe2ce6e0u,0xa3014314u,0x4e0811a1u,
			0xf7537e82u,0xbd3af235u,0x2ad7d2bbu,0xeb86d391u
		};
		static const int S[64]=
		{
			7,12,17,22, 7,12,17,22, 7,12,17,22, 7,12,17,22,
			5, 9,14,20, 5, 9,14,20, 5, 9,14,20, 5, 9,14,20,
			4,11,16,23, 4,11,16,23, 4,11,16,23, 4,11,16,23,
			6,10,15,21, 6,10,15,21, 6,10,15,21, 6,10,15,21
		};
		uint32_t m[16];
		for(int i=0;i<16;i++)
			m[i]=(uint32_t)p[i*4]|((uint32_t)p[i*4+1]<<8)|((uint32_t)p[i*4+2]<<16)|((uint32_t)p[i*4+3]<<24);
		uint32_t a=h[0],b=h[1],c=h[2],d=h[3];
		for(int i=0;i<64;i++)
		{
			uint32_t f; int g;
			if(i<16)      {f=(b&c)|(~b&d); g=i;}
			else if(i<32) {f=(d&b)|(~d&c); g=(5*i+1)&15;}
			else if(i<48) {f=b^c^d;       g=(3*i+5)&15;}
			else          {f=c^(b|~d);    g=(7*i)&15;}
			uint32_t tmp=d; d=c; c=b;
			b=b+rol(a+f+K[i]+m[g],S[i]);
			a=tmp;
		}
		h[0]+=a; h[1]+=b; h[2]+=c; h[3]+=d;
	}
	void update_raw(const unsigned char *p,size_t len)
	{
		while(len>0)
		{
			size_t take=64-n;
			if(take>len)take=len;
			memcpy(buf+n,p,take);
			n+=take; p+=take; len-=take;
			if(n==64){block(buf); n=0;}
		}
	}
	void update(const unsigned char *p,size_t len)
	{
		total_bits+=(uint64_t)len*8;
		update_raw(p,len);
	}
	string hex()
	{
		uint64_t bits=total_bits;
		unsigned char pad[72];
		size_t padlen=(n<56)?(56-n):(120-n);
		memset(pad,0,padlen);
		pad[0]=0x80;
		for(int i=0;i<8;i++)pad[padlen+i]=(unsigned char)((bits>>(8*i))&0xff);
		update_raw(pad,padlen+8);
		static const char *hexd="0123456789abcdef";
		string out;
		out.reserve(32);
		for(int i=0;i<4;i++)
		{
			for(int k=0;k<4;k++)
			{
				unsigned char byte=(unsigned char)((h[i]>>(8*k))&0xff);
				out.push_back(hexd[byte>>4]);
				out.push_back(hexd[byte&0x0f]);
			}
		}
		return out;
	}
};
}
static string md5_hex(const string &data)
{
	MD5_CTX ctx;
	ctx.update((const unsigned char*)data.data(),data.size());
	return ctx.hex();
}

//-----------------------------------------------------------------------------------------------------------//
static string exe_dir(void)
{
	char buf[4096];
	ssize_t n=readlink("/proc/self/exe",buf,sizeof(buf)-1);
	if(n<=0)return string();
	buf[n]='\0';
	string p(buf);
	size_t pos=p.find_last_of('/');
	if(pos==string::npos)return string();
	return p.substr(0,pos);
}

//---- normalise a component id: drop blanks/underscores, upper case, max 3 chars ----//
static string norm_id(const char *id3)
{
	string out;
	if(id3==NULL)return out;
	for(int i=0;i<3 && id3[i]!='\0';i++)
	{
		char c=id3[i];
		if(c==' ' || c=='_' || c=='\t')continue;
		if(c>='a' && c<='z')c=(char)(c-32);
		out.push_back(c);
	}
	return out;
}

static string trim(const string &s)
{
	size_t b=0,e=s.size();
	while(b<e && (s[b]==' '||s[b]=='\t'||s[b]=='\r'||s[b]=='\n'))b++;
	while(e>b && (s[e-1]==' '||s[e-1]=='\t'||s[e-1]=='\r'||s[e-1]=='\n'))e--;
	return s.substr(b,e-b);
}

static bool file_exists(const string &p)
{
	struct stat st;
	if(p.empty())return false;
	if(stat(p.c_str(),&st)!=0)return false;
	return S_ISREG(st.st_mode);
}

//-----------------------------------------------------------------------------------------------------------//
const char* CCD_Builtin_Date(){return CCD_BUILTIN_DATE;}
const char* CCD_Builtin_Md5(){return CCD_BUILTIN_MD5;}
int CCD_Builtin_Entries(){return CCD_BUILTIN_ENTRIES;}

bool CCD_Has_TSV(){return g_rows>0;}
int CCD_TSV_Rows(){return g_rows;}
string CCD_TSV_Path(){return g_path;}
string CCD_TSV_Md5(){return g_md5;}

bool CCD_Is_Water(const char *id3)
{
	return norm_id(id3)=="HOH";
}

//---- load the override TSV ----//
bool CCD_Load_TSV(string &err)
{
	err="";
	g_loaded=true;
	g_rows=0;
	g_path="";
	g_md5="";
	g_tsv_pdbx.clear();
	g_tsv_cameo.clear();
	g_tsv_index.clear();
	//-- resolve the path --//
	string path;
	int explicit_path=0;
	if(CCD_TSV_PATH!="")
	{
		path=CCD_TSV_PATH;
		explicit_path=1;
	}
	else
	{
		const char *env=getenv("LIGTOOL_CCD");
		if(env!=NULL && env[0]!='\0')
		{
			path=env;
			explicit_path=1;
		}
		else
		{
			string dir=exe_dir();
			if(dir=="")dir=".";
			path=dir+"/ccd_override.tsv";
		}
	}
	//-- missing table: hard error only if the user asked for it explicitly --//
	if(!file_exists(path))
	{
		if(explicit_path==1)
		{
			err="CCD override table not found or not a regular file: "+path;
			return false;
		}
		return true; //no default table next to the executable => builtin only
	}
	//-- read --//
	ifstream fin(path.c_str(),ios::in|ios::binary);
	if(fin.fail()!=0)
	{
		err="cannot open CCD override table: "+path;
		return false;
	}
	stringstream ss;
	ss<<fin.rdbuf();
	fin.close();
	string content=ss.str();
	g_path=path;
	g_md5=md5_hex(content);
	//-- parse --//
	int line_no=0;
	int row=0;
	size_t pos=0;
	while(pos<=content.size())
	{
		size_t nl=content.find('\n',pos);
		string line;
		if(nl==string::npos)
		{
			if(pos>=content.size())break;
			line=content.substr(pos);
			pos=content.size()+1;
		}
		else
		{
			line=content.substr(pos,nl-pos);
			pos=nl+1;
		}
		line_no++;
		string t=trim(line);
		if(t.empty())continue;
		if(t[0]=='#')continue;
		//split by TAB: id <TAB> pdbx <TAB> cameo
		vector <string> field;
		size_t p0=0;
		for(;;)
		{
			size_t tab=line.find('\t',p0);
			if(tab==string::npos)
			{
				field.push_back(trim(line.substr(p0)));
				break;
			}
			field.push_back(trim(line.substr(p0,tab-p0)));
			p0=tab+1;
		}
		if((int)field.size()!=3)
		{
			stringstream m;
			m<<path<<":"<<line_no<<": expected 3 TAB-separated columns (id<TAB>pdbx<TAB>cameo), got "<<field.size();
			err=m.str();
			return false;
		}
		string key=norm_id(field[0].c_str());
		if(key.empty() || key.size()>3)
		{
			stringstream m;
			m<<path<<":"<<line_no<<": invalid component id '"<<field[0]<<"' (1-3 alphanumeric characters expected)";
			err=m.str();
			return false;
		}
		if(field[1].empty())
		{
			stringstream m;
			m<<path<<":"<<line_no<<": empty pdbx column for id '"<<field[0]<<"'";
			err=m.str();
			return false;
		}
		if(field[2].size()!=1)
		{
			stringstream m;
			m<<path<<":"<<line_no<<": CAMEO column must be one of I/O/P/N/X, got '"<<field[2]<<"'";
			err=m.str();
			return false;
		}
		char cam=(char)toupper((unsigned char)field[2][0]);
		if(cam!='I' && cam!='O' && cam!='P' && cam!='N' && cam!='X')
		{
			stringstream m;
			m<<path<<":"<<line_no<<": CAMEO column must be one of I/O/P/N/X, got '"<<field[2]<<"'";
			err=m.str();
			return false;
		}
		if(g_tsv_index.find(key)!=g_tsv_index.end())
		{
			stringstream m;
			m<<path<<":"<<line_no<<": duplicate component id '"<<key<<"'";
			err=m.str();
			return false;
		}
		g_tsv_index[key]=CCD_TSV_INDEX_BASE+row;
		g_tsv_pdbx[key]=field[1];
		g_tsv_cameo[key]=string(1,cam);
		row++;
	}
	g_rows=row;
	return true;
}

//---- builtin first, TSV second ----//
bool CCD_Resolve(const char *id3,int builtin_index,int &out_index,string &pdbx,string &cameo)
{
	if(builtin_index>=0)
	{
		out_index=builtin_index;
		const char *p=Ligand_PDBX(builtin_index);
		const char *c=Ligand_CAMEO(builtin_index);
		pdbx=(p==NULL)?"?":p;
		cameo=(c==NULL)?"X":c;
		if(cameo.empty())cameo="X";
		return true;
	}
	string key=norm_id(id3);
	map <string,int>::iterator it=g_tsv_index.find(key);
	if(it==g_tsv_index.end())return false;
	out_index=it->second;
	pdbx=g_tsv_pdbx[key];
	cameo=g_tsv_cameo[key];
	return true;
}

bool CCD_Warn_Unknown_Once(const char *id3)
{
	string key=norm_id(id3);
	if(g_warned_ids.find(key)!=g_warned_ids.end())return false;
	g_warned_ids.insert(key);
	return true;
}

void CCD_Coverage_Add(const string &group_key,bool known,const char *id3,bool water)
{
	if(water==true)return;              //water is intentionally not a CCD ligand (matches the builtin generator)
	g_het_groups.insert(group_key);
	if(known==false)g_unknown_ids.insert(norm_id(id3));
}

void CCD_Coverage_Report(FILE *fp)
{
	fprintf(fp,"ccd coverage: %d HETATM groups, %d unknown components\n",
		(int)g_het_groups.size(),(int)g_unknown_ids.size());
}

void CCD_Log_Source(FILE *fp)
{
	fprintf(fp,"[LIG_Tool] ccd: builtin=%s/md5:%s/entries:%d",
		CCD_Builtin_Date(),CCD_Builtin_Md5(),CCD_Builtin_Entries());
	if(g_path=="")fprintf(fp," tsv=none");
	else fprintf(fp," tsv=%s/rows:%d/md5:%s",g_path.c_str(),g_rows,g_md5.substr(0,8).c_str());
	fprintf(fp," mode=%s\n",(CCD_WARN_MODE==1)?"warn":"strict");
}

void CCD_Print_Version(FILE *fp)
{
	fprintf(fp,"LIG_Tool 1.07-tsv (CCD override build, compiled %s)\n",__DATE__);
	fprintf(fp,"  ccd builtin : date=%s md5=%s entries=%d\n",
		CCD_Builtin_Date(),CCD_Builtin_Md5(),CCD_Builtin_Entries());
	if(g_path=="")fprintf(fp,"  ccd override: none (builtin only)\n");
	else fprintf(fp,"  ccd override: path=%s rows=%d md5=%s\n",g_path.c_str(),g_rows,g_md5.c_str());
	fprintf(fp,"  ccd mode    : %s\n",(CCD_WARN_MODE==1)?"warn (skip unknown)":"strict (fail on unknown)");
}
