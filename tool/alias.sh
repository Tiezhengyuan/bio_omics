# aliases for bio-omics
# source this file from ~/.bashrc:  source /home/yuan/bio/bio_omics/tool/alias.sh

# database container
alias docker-db="cd /home/yuan/bio/bio_omics && docker compose up -d"
# mysql client (host install)
alias db="mysql -u admin -padmin COMPLEX2"
# alias db="docker exec -it bomics-db mysql -u admin -p"

# CLI shortcut
alias bomics="uv --directory=/home/yuan/bio/bio_omics run bomics"
