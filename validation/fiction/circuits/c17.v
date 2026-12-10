module top( a , b , c , d , e , y , z );
  input a , b , c , d , e ;
  output y , z ;
  wire n1 , n2 , n3 , n4 , n5 , n6 , n7 , n8 , n9 , n10 , n11 , n12 ;
  assign n1 = a & c ;
  assign n2 = ~n1 ;
  assign n3 = c & d ;
  assign n4 = ~n3 ;
  assign n5 = b & n4 ;
  assign n6 = ~n5 ;
  assign n7 = n4 & e ;
  assign n8 = ~n7 ;
  assign n9 = n2 & n6 ;
  assign n10 = ~n9 ;
  assign y = n10 ;
  assign n11 = n6 & n8 ;
  assign n12 = ~n11 ;
  assign z = n12 ;
endmodule
